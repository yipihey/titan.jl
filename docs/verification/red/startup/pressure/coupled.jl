# Cross the control and trial clocks on the frozen initial states.
# No trial beyond step zero is advanced by this script.
include("nested.jl")

function paired(parent,subset,pin,last,out)
    original = trial(parent,"docs/verification/continuum/angular/transient/prefix.sha256",27)
    modified = trial(subset,pin,parse(Int,last))
    @assert original.first.r==modified.first.r && original.first.u!=modified.first.u
    @assert original.first.rho[1]==modified.first.rho[1]
    @assert original.first.T[1]==modified.first.T[1]
    @assert modified.first.u[1]==0 && all(<(0),modified.first.u[2:end])
    comparison((original,modified),(54,59),out)
end
paired(ARGS...)
