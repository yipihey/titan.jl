# Replay a continuous interval without resetting the controller or transfer cache.
include("refine_cloud_step.jl")
using Titan.Trbdf2: _transfer!

function graded_window(lit,run,out,first_arg,last_arg)
    tables = replay_tables(lit,run)
    latest,cfg,bc = Experiment.restore(run;exact_runtime=true)
    lo,hi = parse.(Int,(first_arg,last_arg))
    0<lo<hi<=latest.step && Threads.nthreads()==1 || error("Need published range and one thread")
    paths = [joinpath(run,"ck",@sprintf("ck_%09d.h5",i)) for i in lo-1:hi]
    hashes = Experiment.digest.(paths)
    st,a = load_checkpoint(first(paths))
    cfg==a && st.step==lo-1 || error("Invalid start")
    L = Experiment.check_layout(st,cfg)
    nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(tables,st.nz)
    check_h2_mode(st,cfg,lines)
    sink = _line_snapshot(st,build_old_stage(st,cfg),cfg,bc,L,st.dt_next,1.,nothing)
    _transfer!(lines,sink,cfg,bc)
    lines.ws.pops==st.h2_pops || error("Population mismatch")
    stage = copy(st)
    mkdir(out)
    for (i,step) in enumerate(lo:hi)
        reference,b = load_checkpoint(paths[i+1])
        cfg==b && reference.step==step || error("Invalid reference")
        gm,tr,re = nk.gmres_total,lines.transfers,lines.reuses
        midpoint_log,error_log = NamedTuple[],NamedTuple[]
        t = @timed advance_step!(st,nk,cfg,bc,L;lines,st_g_out=stage,midpoint_log,error_log)
        r = t.value
        r.ok && isequal(st,reference) || error("State mismatch at step $step")
        row = (;step,warmup=step==lo,start_sha=hashes[i],end_sha=hashes[i+1],
            r.dt_used,st.dt_next,r.niters,gmres=nk.gmres_total-gm,
            transfers=lines.transfers-tr,reuses=lines.reuses-re,wall_s=t.time,
            compile_s=t.compile_time,gc_s=t.gctime,bytes=t.bytes)
        Experiment.append_row(joinpath(out,"window.csv"),row)
        println("Matched step ",step," in ",t.time," s")
        flush(stdout)
    end
    hashes==Experiment.digest.(paths) || error("Reference changed")
end

abspath(PROGRAM_FILE)==(@__FILE__) && graded_window(ARGS...)
