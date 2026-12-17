# Compare proposal rules and temporal refinements at one exact physical clock.
include("probe_cloud_growth.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_refinement.jl")

function retry_window(root,lit,out,first,last,arms...)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    pin=joinpath(root,"pin","prefix.sha256")
    verify_cloud_inputs(root,pin,first,last)
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    @assert cfg.solver.h2_iteration==:secant && cfg.solver.correct_thermal_groups
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    tables=Experiment.H2Inputs.load(lit)
    Experiment.CIAInputs.prepare(lit,cfg,tables)
    goal=_clock(archived_cloud_state(root,cfg,last))
    mkdir(out)
    for arm in arms
        @assert arm in ("control","predict","matched","half","quarter")
        predict_curvature[]=arm=="predict"
        pieces=arm=="half" ? 2 : arm=="quarter" ? 4 : 1
        st=archived_cloud_state(root,cfg,first)
        lines=Experiment.H2Coupling(tables,st.nz)
        prob=(;st,cfg,bc)
        dir=mkdir(joinpath(out,arm))
        mkdir(joinpath(dir,"ck"))
        Experiment.initialize(dir,prob)
        while _clock(st)<goal
            empty!(attempts)
            before=st.step
            proposal=st.dt_next
            if arm in ("control","predict")
                cap=arm=="control" ? proposal :
                    refinement_cap(_clock(st),goal,proposal,cfg.solver.dt_min,true)
            else
                # Resolve each original duration by an exact power-of-two
                # subdivision. Do not enlarge the controller proposal.
                ref=first+1+div(before-first,pieces)
                cap=archived_cloud_state(root,cfg,ref).dt/pieces
                @assert cap<=proposal
            end
            Experiment.run(dir,prob,1,5400.,1,1,Inf;lines,dt_cap=cap)
            @assert st.step==before+1 && _clock(st)<=goal
            for row in attempts
                Experiment.append_row(joinpath(dir,"attempts.csv"),row)
            end
            Experiment.append_row(joinpath(dir,"schedule.csv"),(;step=st.step,proposal,cap))
            @assert isequal(archived_cloud_state(dir,cfg,st.step),st)
            if arm=="control"
                @assert isequal(st,archived_cloud_state(root,cfg,st.step))
            elseif arm!="predict"
                @assert st.dt==cap
                if (st.step-first)%pieces==0
                    @assert _clock(st)==_clock(archived_cloud_state(root,cfg,ref))
                end
            end
        end
        @assert _clock(st)==goal
        verify_cloud_inputs(root,pin,first,last)
        println("Completed ",arm," at ",st.step)
        flush(stdout)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    if first(ARGS)=="--exchange"
        popfirst!(ARGS)
        @assert all(arm in ("matched","half","quarter") for arm in ARGS[6:end])
        include("trial_exchange.jl")
        ExchangeTrial.install()
    end
    instrument(false)
    Base.invokelatest(retry_window,ARGS[1:3]...,parse.(Int,ARGS[4:5])...,ARGS[6:end]...)
end
