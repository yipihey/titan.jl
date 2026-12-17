include("../scripts/cloud_error_terms.jl")

# Preserve the overall radiation maximum and the maximum for each band.
function track(family::Symbol,k,component,value,weight,scale,before,mid,after)
    args=(k,component,value,weight,scale,before,mid,after)
    invoke(track,NTuple{9,Any},family,args...)
    if family===:E
        invoke(track,NTuple{9,Any},Symbol("E",component),args...)
    end
end
