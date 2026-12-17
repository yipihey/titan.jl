# Follow one uninterrupted predictor replay to a sequence of reference clocks.
# Reference checkpoints supply only stop times after the initial state.
include("probe_line_history.jl")
include("../scripts/cloud_refinement.jl")

function window(run,lit,pin,out,first,last,arm)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    verify_cloud_inputs(run,pin,first,last)
    base=Titan.load_config(joinpath(run,"config.toml"))
    @assert base.solver.h2_iteration==:secant && base.solver.correct_thermal_groups
    cfg=line_config(base,arm)
    tables=Experiment.H2Inputs.load(lit)
    Experiment.CIAInputs.prepare(lit,cfg,tables)
    bc=Experiment.read_boundary(joinpath(run,"boundary.toml"))
    st=archived_cloud_state(run,base,first)
    lines=Experiment.H2Coupling(tables,st.nz)
    prob=(;st,cfg,bc)
    mkdir(out)
    mkdir(joinpath(out,"ck"))
    Experiment.initialize(out,prob)
    for ref in first+1:last
        goal=_clock(archived_cloud_state(run,base,ref))
        @assert _clock(st)<goal
        while _clock(st)<goal
            empty!(trace)
            empty!(attempts)
            before=st.step
            proposal=st.dt_next
            cap=refinement_cap(_clock(st),goal,proposal,cfg.solver.dt_min,true)
            Experiment.run(out,prob,1,5400.,1,1,Inf;lines,dt_cap=cap)
            @assert st.step==before+1 && _clock(st)<=goal
            for (log,rows) in (("iterations",trace),("attempts",attempts)), row in rows
                Experiment.append_row(joinpath(out,log*".csv"),merge((;step=st.step),row))
            end
            @assert isequal(archived_cloud_state(out,cfg,st.step),st)
            Experiment.append_row(joinpath(out,"schedule.csv"),
                (;step=st.step,ref,arm,proposal,cap,reached=_clock(st)==goal))
        end
    end
    @assert isequal(archived_cloud_state(out,cfg,first),archived_cloud_state(run,base,first))
    verify_cloud_inputs(run,pin,first,last)
end

if abspath(PROGRAM_FILE)==@__FILE__
    install_history()
    Base.invokelatest(window,ARGS[1:4]...,parse.(Int,ARGS[5:6])...,ARGS[7])
end
