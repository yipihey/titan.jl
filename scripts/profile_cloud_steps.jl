# Profile complete accepted cloud steps, including rejected proposals.
# Use the run's archived solver in a fresh Julia process. The first step
# warms the code and transient caches. --trial benchmarks another revision
# without sampling and saves each result in a new isolated directory.
# --timing disables sampling while retaining exact checkpoint comparisons.
using Titan, Profile
using Titan.Trbdf2: H2Coupling, advance_step!
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("replay_tables.jl")
include("verified_cloud.jl")

function profile_step!(st,nk,cfg,bc,L,lines,target)
    advance_step!(st,nk,cfg,bc,L;lines,target)
end

function profiles(tables,root,manifest,out,first,last,target;trial=false,sample=!trial)
    trial && sample && error("Sampling requires replay verification")
    1 <= first < last || error("Need a warmup step and at least one timed step")
    latest,cfg,bc = verified_replay_context(root,manifest,(first-1):last;exact_runtime=true)
    last <= latest.step || error("Unpublished interval")
    st = archived_cloud_state(root,cfg,first-1)
    L = Experiment.check_layout(st,cfg)
    nk = Titan.NewtonKrylov.NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(replay_tables(tables,root),st.nz)
    mkdir(out)
    # A single thread and multi-second timesteps permit sparse sampling.
    # Keep the sampling buffer bounded and clear it between steps.
    sample && Profile.init(n=4_000_000,delay=0.01)
    for k in first:last
        gm,tr,re = nk.gmres_total,lines.transfers,lines.reuses
        rn,rt = st.ctrl.n_reject_newton,st.ctrl.n_reject_err
        dual = Titan.Residuals._ATOM_SOLVES_DUAL[]
        if !sample || k == first
            m = @timed profile_step!(st,nk,cfg,bc,L,lines,target)
        else
            Profile.clear()
            @profile begin
                m = @timed profile_step!(st,nk,cfg,bc,L,lines,target)
            end
        end
        peak = Sys.maxrss()
        res = m.value
        dual_calls = Titan.Residuals._ATOM_SOLVES_DUAL[] - dual
        res.ok && st.step == k || error("Failed step $k")
        if trial
            save_checkpoint(joinpath(out,"trial-$k.h5"),st,cfg)
        else
            isequal(st,archived_cloud_state(root,cfg,k)) || error("Replay diverged at step $k")
        end
        row = (;step=k,warmup=k==first,dt_s=res.dt_used,newton=res.niters,
               gmres=nk.gmres_total-gm,transfers=lines.transfers-tr,reuses=lines.reuses-re,
               rejected_newton=st.ctrl.n_reject_newton-rn,rejected_error=st.ctrl.n_reject_err-rt,
               wall_s=m.time,compile_s=m.compile_time,gc_s=m.gctime,allocated_bytes=m.bytes,
               peak_rss_bytes=peak,
               state_bytes=Base.summarysize(st),newton_bytes=Base.summarysize(nk),
               line_bytes=Base.summarysize(lines))
        trial && (row = (;row..., dual_calls))
        Experiment.append_row(joinpath(out,"cost.csv"),row)
        println(row)
        flush(stdout)
        (!sample || k == first) && continue
        for format in (:flat,:tree)
            open(joinpath(out,"$k-$format.txt"),"w") do io
                Profile.print(IOContext(io,:displaysize=>(24,300));format,sortedby=:count,C=false)
            end
        end
    end
    verify_cloud_inputs(root,manifest,first-1,last)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    mode = length(ARGS)==8 ? ARGS[end] : ""
    length(ARGS)==7 || mode in ("--trial","--timing") ||
        error("Expected TABLES RUN PIN OUT FIRST LAST TARGET_S [--trial|--timing]")
    profiles(ARGS[1:4]...,parse(Int,ARGS[5]),parse(Int,ARGS[6]),parse(Float64,ARGS[7]);
             trial=mode=="--trial",sample=isempty(mode))
end
