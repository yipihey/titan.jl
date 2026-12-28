# Offline only. The added method lives only in this replay process.
include(abspath("scripts/graded_line_interval.jl"))
include("intervals.jl")
import Titan.Trbdf2: _peak
const chemistry_factor = Ref(1.0)

# Repeat the factor-four sensitivity experiment on chemistry alone.
# Keep the production species offsets, weights and all other tests.
function _peak(old, family::Symbol, k, component, value, weight, scale, before, mid, after)
    score = family === :x ? value / chemistry_factor[] : value
    invoke(_peak,Tuple{Vararg{Any,10}},old,family,k,component,score,weight,scale,before,mid,after)
end

function replay(lit,root,out,interval="shell78",previous=nothing)
    start,stop,_,prior = interval_spec(interval)
    isnothing(prior)==isnothing(previous) || error("Wrong previous replay")
    Threads.nthreads()==1 && Experiment.BLAS.get_num_threads()==1 || error("Expected serial replay")
    tables = replay_tables(lit,root)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    latest.step>=stop && cfg.solver.dterr_rtol==0.0003125 || error("Expected Run 110")
    mkdir(out)
    refs = Dict{Int,SimState}()
    files = [joinpath(root,"ck",@sprintf("ck_%09d.h5",i)) for i in start:stop]
    hashes = Experiment.digest.(files)
    for (i,path,hash) in zip(start:stop,files,hashes)
        s,c = load_checkpoint(path)
        c==cfg && s.step==i || error("Changed input")
        # Only the starting state and final control steps need to stay resident.
        (i==start || i>=stop-2) && (refs[i]=s)
        Experiment.append_row(joinpath(out,"inputs.csv"),(;step=i,hash,s.time,s.time_lo))
    end
    # The core study already has a scheduled output. For the free-step
    # interval land halfway through its last step as in line_interval.
    target = interval=="shell78" ? refs[stop-1].time + refs[stop].dt/2 : refs[stop].time
    control = evolve_interval(tables,cfg,bc,refs[stop-2],target,out,"control",refs)
    control.step==stop || error("Unexpected control step count")
    interval!="shell78" && !isequal(control,refs[stop]) && error("Changed archived endpoint")
    save_checkpoint(joinpath(out,"control.h5"),control,cfg)
    chemistry_factor[] = 4.
    initial = refs[start]
    if !isnothing(previous)
        # Follow the experimental trajectory, retaining its own controller history.
        base,c = load_checkpoint(joinpath(previous,"control.h5"))
        c==cfg && isequal(initial,base) || error("Different reference interval")
        path = joinpath(previous,"step-$prior.h5")
        initial,c = load_checkpoint(path)
        c==cfg && initial.step==prior && refinement_clock(initial)==refinement_clock(base) ||
            error("Wrong chemistry trial endpoint")
        Experiment.append_row(joinpath(out,"origin.csv"),(;step=initial.step,hash=Experiment.digest(path)))
    end
    trial = evolve_interval(tables,cfg,bc,initial,target,out,"both",refs)
    # "both" requests per-step checkpoint output from the shared driver.
    # The trial factor is external to the stored configuration.
    a,c = load_checkpoint(joinpath(out,"step-$(trial.step-2).h5"))
    c==cfg || error("Wrong restart configuration")
    final = evolve_interval(tables,cfg,bc,a,target,out,"restart",refs)
    isequal(final,trial) && hashes==Experiment.digest.(files) || error("Changed state")
    println("Verified restart and matched clock at ",trial.step)
end
abspath(PROGRAM_FILE)==(@__FILE__) && replay(ARGS...)
