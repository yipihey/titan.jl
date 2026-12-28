# Reference uses Run 110's original source and accepted prefix.
# Trial uses the same source plus optical.patch in a separate checkout.
include(abspath("scripts/graded_line_interval.jl"))

function run_pulse(lit,root,out,mode; first_step=3629, last_step=3687, target=136594496840000.,
                   rtol_factor=1.)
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
    first = mode=="reference" ? last_step-1 : first_step
    start = checkpoint(first)
    @assert refinement_clock(start)<(target,0.)<=refinement_clock(checkpoint(last_step))
    @assert isfinite(rtol_factor) && rtol_factor>0 && (mode=="trial" || rtol_factor==1.)
    if mode=="tight" || rtol_factor!=1.
        settings = Titan.Config.config_to_dict(cfg)
        settings["solver"]["dterr_rtol"] *= (mode=="tight" ? 0.25 : rtol_factor)
        cfg = Titan.Config.config_from_dict(settings)
        @assert Titan.Config.config_to_dict(cfg)==settings
    end
    last = evolve_interval(tables,cfg,bc,start,target,out,"both",nothing)
    mode=="reference" && @assert last.step==last_step
    prior = last.step==first+1 ? start : first_state(out,last.step-1,cfg)
    replay = evolve_interval(tables,cfg,bc,prior,target,out,"restart",nothing)
    @assert isequal(last,replay)
end

function first_state(out,step,cfg)
    s,c = load_checkpoint(joinpath(out,"step-$step.h5"))
    @assert c==cfg && s.step==step
    s
end
abspath(PROGRAM_FILE)==(@__FILE__) && run_pulse(ARGS...)
