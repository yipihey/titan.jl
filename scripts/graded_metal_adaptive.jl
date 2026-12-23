# Compare GPU prediction after enabling both existing CPU iteration options.
include("graded_metal_step.jl")

function monitor_backend(gpu,out)
    enabled[] = gpu
    empty!(passes)
    Predictor.gpu_seconds[] = 0.0
    function record(row,bytes)
        length(passes)==row.transfers>0 || error("Untracked transfer")
        all(p->p[1]==Int(gpu) && p[2]>0,passes) || error("Unverified line transfer")
        detail = (;row.label,row.step,gpu,bytes,cpu_passes=sum(p[2] for p in passes),
                  fallbacks=count(last,passes),predictor_s=Predictor.gpu_seconds[])
        Experiment.append_row(joinpath(out,"backend.csv"),detail)
        empty!(passes)
        Predictor.gpu_seconds[] = 0.0
    end
end

function metal_adaptive(lit,root,out,start,count)
    Threads.nthreads()==1 && Experiment.BLAS.get_num_threads()==1 || error("One thread required")
    line_interval(lit,root,out,start,"adaptive",count;backend=monitor_backend)
end
abspath(PROGRAM_FILE)==(@__FILE__) && metal_adaptive(ARGS...)
