# Recover the internal TR state from an independently verified coupled advance.
include("graded_line_options.jl")
using Printf: @sprintf

function capture(lit,root,out,steps...)
    Threads.nthreads()==1 && Experiment.BLAS.get_num_threads()==1 || error("One CPU required")
    tables = replay_tables(lit,root)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    mkdir(out)
    for key in steps
        step = parse(Int,key)
        1<=step<=latest.step || error("Unpublished step")
        paths = [joinpath(root,"ck",@sprintf("ck_%09d.h5",i)) for i in step-1:step]
        hashes = Experiment.digest.(paths)
        (a,c),(b,d) = load_checkpoint.(paths)
        c==cfg==d && a.step+1==b.step==step || error("Different steps or controls")
        trial = line_trial(tables,a,b,cfg,bc,out,"control")
        file = joinpath(out,"tr-$step.h5")
        save_checkpoint(file,trial.stage,cfg)
        s,e = load_checkpoint(file)
        e==cfg && isequal(s,trial.stage) || error("Lossy TR record")
        Experiment.digest.(paths)==hashes || error("Changed input")
        Experiment.append_row(joinpath(out,"inputs.csv"),
            (;step,start=hashes[1],stop=hashes[2],stage=Experiment.digest(file)))
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && capture(ARGS...)
