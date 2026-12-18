# Load only the changed formal solution into the original solver.
# Leave its gas physics, nonlinear recovery and controller untouched.
include("../scripts/profile_cloud_steps.jl")

function install_population_sweep(project)
    file = "src/kinetics/H2Formal.jl"
    before,after = joinpath(pkgdir(Titan),file),joinpath(project,file)
    Experiment.digest(before)=="0333910f7356e12a4d2ccca23e9cf5d6b5bead6e0c55800da4103405bc8ba255" ||
        error("Unexpected reference H₂ solver")
    Experiment.digest(after) in (
        "f837e72c35eb39209af610768bded5450d1acdfc1971c402a4bd551f319d11f8", # population moments
        "834966b3039871115ec8c5664392283041c623c911dff90ab6e66a156125bc18", # plus shell envelopes
    ) ||
        error("Unexpected candidate H₂ solver")
    src = read(after,String)
    marker = "@inline function _bins!"
    @assert count(marker,src)==1
    Base.include_string(Titan.H2Lines,src[first(findfirst(marker,src)):end],after)
end

function replay_population_sweep(project,tables,root,out)
    @assert Threads.nthreads()==Experiment.BLAS.get_num_threads()==1
    project=="-" || install_population_sweep(project)
    pin = joinpath(root,"pin","prefix.sha256")
    _,cfg,bc = verified_replay_context(root,pin,1021:1024)
    st = archived_cloud_state(root,cfg,1021)
    L = Experiment.check_layout(st,cfg)
    nk = Titan.NewtonKrylov.NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(replay_tables(tables,root),st.nz)
    stage = copy(st)
    mkdir(out)
    for k in 1022:1024
        gm,tr,re = nk.gmres_total,lines.transfers,lines.reuses
        timing = @timed Base.invokelatest(advance_step!,st,nk,cfg,bc,L;lines,target=3.15576e14,
                                          dt_cap=Inf,st_g_out=stage,midpoint_log=NamedTuple[])
        res = timing.value
        @assert res.ok && st.step==k
        ref = archived_cloud_state(root,cfg,k)
        save_checkpoint(joinpath(out,"trial-$k.h5"),st,cfg)
        row = (;step=k,warmup=k==1022,dt_s=res.dt_used,newton=res.niters,
               gmres=nk.gmres_total-gm,transfers=lines.transfers-tr,reuses=lines.reuses-re,
               wall_s=timing.time,compile_s=timing.compile_time,gc_s=timing.gctime,
               allocated_bytes=timing.bytes,peak_rss_bytes=Sys.maxrss(),exact=isequal(st,ref))
        Experiment.append_row(joinpath(out,"cost.csv"),row)
        println(row)
        flush(stdout)
        if !row.exact
            for key in fieldnames(typeof(st))
                isequal(getfield(st,key),getfield(ref,key)) || println("Different ",key)
            end
            error("Replay diverged at $k")
        end
    end
    verify_cloud_inputs(root,pin,1021:1024)
end

if first(ARGS)=="--errors"
    popfirst!(ARGS)
    include("lw_error_terms.jl")
    install_error_trace()
    Base.invokelatest(replay_population_sweep,ARGS...)
    @assert unique(r.step for r in history)==collect(1022:1024)
    for row in history
        Experiment.append_row(joinpath(last(ARGS),"peaks.csv"),row)
    end
else
    replay_population_sweep(ARGS...)
end
