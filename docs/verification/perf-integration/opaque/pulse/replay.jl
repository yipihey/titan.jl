include(abspath("docs/verification/graded-transfer/options/cloud209/branch/front/streaming/pulse/replay.jl"))
include("../adapter.jl")

label = ARGS[4]
@assert label in ("reference","opaque","loose","rtol02")
method[] = label=="reference" ? :archive : :opaque
run_pulse(ARGS[1:3]...,label=="reference" ? "reference" : "trial";
          first_step=5300,last_step=5330,target=136594561701500.,
          rtol_factor=label=="rtol02" ? 64. : label=="loose" ? 4. : 1.)
@assert calls[]>0
if label!="reference"
    @assert calls[]==length(iterations)
    for (call,niters) in enumerate(iterations)
        Experiment.append_row(joinpath(ARGS[3],"ali.csv"),(;call,niters))
    end
end
