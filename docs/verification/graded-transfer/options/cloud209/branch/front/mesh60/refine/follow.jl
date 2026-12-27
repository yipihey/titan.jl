include(abspath("scripts/graded_line_interval.jl"))

function follow(lit,root,fine,trial,out,interval="first")
    target,prior,file,expected = if interval=="first"
        (136593140000000.,359,"next-350.h5",351)
    elseif interval=="core"
        (136594440000000.,454,"step-360.h5",360)
    elseif interval=="molecular"
        (136594465053000.,570,"step-464.h5",464)
    elseif interval=="formation"
        (136594465280000.,630,"step-583.h5",583)
    elseif interval=="shock"
        (136594465340000.,706,"step-650.h5",650)
    else
        error("Unknown comparison interval")
    end
    (;cfg,bc) = Experiment.restore(root)
    tables = replay_tables(lit,cfg)
    mkdir(out)
    # Last archived fine-grid step strictly before the common clock.
    control,c = load_checkpoint(joinpath(fine,"ck",@sprintf("ck_%09d.h5",prior)))
    start,b = load_checkpoint(joinpath(trial,file))
    @assert cfg==c==b && control.r==start.r && start.step==expected
    if interval=="core"
        @assert refinement_clock(start)==(136593140000000.,0.)
    elseif interval=="molecular"
        @assert refinement_clock(start)==(136594440000000.,0.)
    elseif interval=="formation"
        @assert refinement_clock(start)==(136594465053000.,0.)
    elseif interval=="shock"
        @assert refinement_clock(start)==(136594465280000.,0.)
    end
    @assert Experiment.digest(joinpath(root,"boundary.toml"))==Experiment.digest(joinpath(fine,"boundary.toml"))
    ref = evolve_interval(tables,cfg,bc,control,target,out,"reference",nothing)
    save_checkpoint(joinpath(out,"control.h5"),ref,cfg)
    evolved = evolve_interval(tables,cfg,bc,start,target,out,"both",nothing)
    # Reload the penultimate state with a fresh solver workspace.
    state,c = load_checkpoint(joinpath(out,"step-$(evolved.step-1).h5"))
    @assert c==cfg
    replay = evolve_interval(tables,cfg,bc,state,target,out,"restart",nothing)
    @assert isequal(evolved,replay)
end

follow(ARGS...)
