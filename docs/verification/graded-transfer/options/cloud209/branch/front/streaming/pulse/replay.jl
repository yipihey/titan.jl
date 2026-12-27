# Reference uses Run 110's original source and accepted prefix.
# Trial uses the same source plus optical.patch in a separate checkout.
include(abspath("scripts/graded_line_interval.jl"))

function run_pulse(lit,root,out,mode)
    mode in ("reference","trial","tight") || error("Unknown pulse path")
    (;cfg,bc) = Experiment.restore(root)
    tables = replay_tables(lit,cfg)
    @assert cfg.radiation.ngroups==6 && cfg.radiation.edges_ev[1:2]==[0.7551,11.2]
    mkdir(out)
    function checkpoint(i)
        path = joinpath(root,"ck",@sprintf("ck_%09d.h5",i))
        st,c = load_checkpoint(path)
        @assert st.step==i && cfg==c
        Experiment.append_row(joinpath(out,"inputs.csv"),(;step=i,hash=Experiment.digest(path)))
        st
    end
    first = mode=="reference" ? 3686 : 3629
    start = checkpoint(first)
    target = 136594496840000.
    @assert refinement_clock(start)<(target,0.)<refinement_clock(checkpoint(3687))
    if mode=="tight"
        # Quarter the global curvature tolerance to target half steps
        # for smooth evolution, including changes of the limiting family.
        settings = Titan.Config.config_to_dict(cfg)
        settings["solver"]["dterr_rtol"] /= 4
        cfg = Titan.Config.config_from_dict(settings)
        @assert Titan.Config.config_to_dict(cfg)==settings
    end
    last = evolve_interval(tables,cfg,bc,start,target,out,"both",nothing)
    mode=="reference" && @assert last.step==3687
    prior = last.step==first+1 ? start : first_state(out,last.step-1,cfg)
    replay = evolve_interval(tables,cfg,bc,prior,target,out,"restart",nothing)
    @assert isequal(last,replay)
end

function first_state(out,step,cfg)
    s,c = load_checkpoint(joinpath(out,"step-$step.h5"))
    @assert c==cfg && s.step==step
    s
end
run_pulse(ARGS...)
