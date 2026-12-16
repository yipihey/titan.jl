# Subdivide only the first coarse step, then return to the same fixed
# physical clocks as the reference. No later cloud snapshot enters.
include("ion_radhydro.jl")

function startup(series,root,tables,out,N,m)
    @assert N>1 && m>1
    mkdir(out)
    state=Ref{Any}()
    save(p)=(state[]=p)
    radhydro(series,root,tables,joinpath(out,"first"),292,N*m,m,0.;reuse=true,save)
    s=state[]
    @assert s.start==m
    # Only the step counter and proposal change at the shared clock.
    resume=merge(s,(start=1,dt=m*s.dt))
    radhydro(series,root,tables,joinpath(out,"rest"),292,N,N,0.;reuse=true,resume)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    startup(ARGS[1:4]...,parse.(Int,ARGS[5:6])...)
end
