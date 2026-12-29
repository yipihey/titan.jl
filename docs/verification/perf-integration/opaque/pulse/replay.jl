include(abspath("docs/verification/graded-transfer/options/cloud209/branch/front/streaming/pulse/replay.jl"))
include("../adapter.jl")

function replay(lit,root,out,label,start_step,stop_step,target)
    @assert Threads.nthreads()==Experiment.BLAS.get_num_threads()==1
    @assert label in ("reference","opaque","loose","rtol02")
    method[] = label=="reference" ? :archive : :opaque
    run_pulse(lit,root,out,label=="reference" ? "reference" : "trial";
              first_step=start_step,last_step=stop_step,target=target,
              rtol_factor=label=="rtol02" ? 64. : label=="loose" ? 4. : 1.)
    @assert calls[]>0
    if label!="reference"
        @assert calls[]==length(iterations)
        for (call,niters) in enumerate(iterations)
            Experiment.append_row(joinpath(out,"ali.csv"),(;call,niters))
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    replay(ARGS...,5300,5330,136594561701500.)
end
