# Measure an entire coupled step, including repeated line solves and retries.
include("refine_cloud_step.jl")
using Profile

function profile_step(lit,run,out,arg)
    tables = replay_tables(lit,run)
    latest,cfg,bc = Experiment.restore(run;exact_runtime=true)
    step = parse(Int,arg)
    0<step<=latest.step || error("Unpublished step")
    paths = [joinpath(run,"ck",@sprintf("ck_%09d.h5",i)) for i in (step-1,step)]
    hashes = Experiment.digest.(paths)
    (initial,a),(reference,b) = load_checkpoint.(paths)
    cfg==a==b && initial.step==step-1 && reference.step==step || error("Invalid checkpoints")
    L = Experiment.check_layout(initial,cfg)
    mkdir(out)
    function replay(pass)
        st = copy(initial)
        nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines = H2Coupling(tables,st.nz)
        check_h2_mode(st,cfg,lines)
        tm = @timed advance_step!(st,nk,cfg,bc,L;lines)
        res = tm.value
        res.ok && isequal(st,reference) || error("Replay did not reproduce")
        row = (;step,pass,start_sha=hashes[1],end_sha=hashes[2],res.dt_used,res.niters,
               gmres=nk.gmres_total,lines.transfers,lines.reuses,wall=tm.time,
               compile=tm.compile_time,gc=tm.gctime,bytes=tm.bytes)
        Experiment.append_row(joinpath(out,"work.csv"),row)
        println(row)
        flush(stdout)
    end
    replay("cold")
    Profile.init(n=4_000_000,delay=0.005)
    Profile.clear()
    @profile replay("warm")
    hashes==Experiment.digest.(paths) || error("Reference changed")
    for fmt in (:flat,:tree)
        open(joinpath(out,"$fmt.txt"),"w") do io
            Profile.print(IOContext(io,:displaysize=>(100,220));format=fmt,sortedby=:count,mincount=5,C=false)
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && profile_step(ARGS...)
