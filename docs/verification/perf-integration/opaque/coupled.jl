# Use f441d875 for all components except the formal line solve.
include(abspath("scripts/graded_line_options.jl"))
include("adapter.jl")

function replay(lit,root,out,steps...)
    tables = replay_tables(lit,root)
    (;cfg,bc) = Experiment.restore(root)
    @assert Threads.nthreads()==Experiment.BLAS.get_num_threads()==1
    mkdir(out)
    for i in parse.(Int,steps)
        paths = [joinpath(root,"ck",@sprintf("ck_%09d.h5",k)) for k in (i-1,i)]
        (st,a),(ref,b) = load_checkpoint.(paths)
        @assert a==b==cfg && st.step+1==ref.step==i
        folder = mkdir(joinpath(out,string(i)))
        previous = nothing
        for (tag,m) in (("control",:archive),("full",:full),("opaque",:opaque),("repeat",:opaque))
            method[]=m
            calls[]=0
            result = line_trial(tables,st,ref,cfg,bc,folder,tag)
            @assert calls[]>0
            @assert result !== nothing
            tag=="repeat" && @assert isequal(result.st,previous)
            previous = result.st
            Experiment.append_row(joinpath(folder,"calls.csv"),(;tag,count=calls[],
                start=Experiment.digest(paths[1]),stop=Experiment.digest(paths[2])))
        end
    end
end
replay(ARGS...)
