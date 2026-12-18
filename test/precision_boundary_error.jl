# Offline replay with the native estimator instrumented before compilation.
include("precision_annuli.jl")
include("../scripts/cloud_error_terms.jl")

function band_error(family,k,component,args...)
    if family===:E
        track(Symbol("group",component),k,component,args...)
        k==101 && track(Symbol("outer",component),k,component,args...)
    else
        track(family,k,component,args...)
    end
end

install_error_trace(;observer=band_error)
audit(ARGS...)
out=ARGS[3]
step=parse(Int,ARGS[4])
@assert Set(r.family for r in history if startswith(string(r.family),"outer"))==
    Set(Symbol("outer",g) for g in 1:6)
for row in history
    @assert row.step==step
    Experiment.append_row(joinpath(out,"errors.csv"),row)
end
