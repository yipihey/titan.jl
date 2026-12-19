# Reconstruct the accepted energy rows in a fresh process. Reuse the
# central energy audit on the eight shells across the temperature front.
include("central_energy.jl")

function temperature_terms(path,n,a,b,cfg,shells)
    # Two paths through the same EOS isolate the temperature increment
    # at fixed initial or final material and radiation fields. These are
    # scratch evaluations only. Neither mixed state is ever stepped.
    function energy(state,temperatures)
        x = copy(state)
        copyto!(x.T,temperatures)
        build_old_stage(x,cfg).e_int
    end
    aa,ab = energy(a,a.T),energy(a,b.T)
    ba,bb = energy(b,a.T),energy(b,b.T)
    for k in shells
        Experiment.append_row(path,(;n,k,T0=a.T[k],T1=b.T[k],
            initial=aa[k],heated=ab[k],cooled=ba[k],final=bb[k]))
    end
end

function measure_controller(lit,root,trial,out;control=trial,record=nothing)
    pin = joinpath(root,"pin","prefix.sha256")
    b,cfg,bc = verified_replay_context(root,pin,1651:1652)
    a = archived_cloud_state(root,cfg,1651)
    ref,c = load_checkpoint(joinpath(control,"n1","trial-1652.h5"))
    @assert cfg==c && isequal(ref,b)
    replay_tables(lit,cfg)
    @assert cfg.mesh.mode==:eulerian && cfg.mesh.regular_centre && a.r[1]==0
    @assert cfg.hydro.compatible_gravity_work && cfg.radiation.compensated_exchange
    shells = 19:26
    mkdir(out)
    flux = joinpath(out,"infrared.csv")
    bands = joinpath(out,"bands.csv")
    open(joinpath(out,"stages.csv"),"w") do io
        for n in (1,2,4)
            dir = joinpath(trial,"n$n")
            s = series(io,trial,"cloud",n,a,cfg,bc;dir,flux,bands,shells,record)
            @assert s.step==a.step+n && _clock(s)==_clock(b)
            temperature_terms(joinpath(out,"eos.csv"),n,a,s,cfg,shells)
        end
    end
    verify_cloud_inputs(root,pin,1651:1652)
end

if abspath(PROGRAM_FILE)==@__FILE__
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    observe_energy()
    Base.invokelatest(measure_controller,ARGS...)
end
