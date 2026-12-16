# Diagnostic process only. Recompute every hit on the exact arguments,
# including the source before the scattering loop. The reference uses
# private transport buffers. The caller receives the normal workspace answer.
include("../scripts/mixed_ir_workspace.jl")
const shadow_scratch=IdDict{DataType,Any}()

function transport!(s,guess::Union{Vector{Float64},SubArray{Float64,1}},bath::Float64,dt::Float64,
                    theta::Float64,chi::Vector{Float64},q::Vector{Float64},scatter::Vector{Float64},::Nothing)
    before=copy(q)
    w=ray_workspace(s)
    old=w.hits
    x=@timed invoke(transport!,Tuple{Any,AbstractVector{Float64},Float64,Float64,Float64,
        Vector{Float64},Vector{Float64},Vector{Float64},Nothing},s,guess,bath,dt,theta,chi,q,scatter,nothing)
    if w.hits>old
        # The prepared input is read only on a hit. No exposure rebuild
        # is part of the cost of executing this immediate duplicate.
        @assert s.prepared.h==C_LIGHT*(theta==0.5 ? dt*(1+B_BDF) : dt)
        @assert s.source===(theta==0.5 ? s.old : s.midpoint)
        shadow=Stream(s.geometry,s.old,s.midpoint,s.endpoint,s.prepared,s.source,0,s.capacity,
                      s.dt1,NamedTuple[],shadow_scratch)
        counts=copy(scatter_counts)
        inner=scatter_inner[]
        y=@timed invoke(transport!,Tuple{Any,Any,Any,Float64,Any,Any,Any,Any,Any},
                        shadow,guess,bath,dt,theta,chi,before,scatter,nothing)
        @assert shadow.calls==1 && scatter_counts[w.response.passes]==counts[w.response.passes]+1
        @assert scatter_inner[]-inner==w.response.inner
        # Exclude the extra measurement from the driver's work ledger.
        copyto!(scatter_counts,counts)
        scatter_inner[]=inner
        a,p,seed=x.value
        b,r,ref=y.value
        @assert isequal(before,q) && isequal(a.energy,b.energy) && isequal(a.average,b.average)
        @assert isequal(a.power_c,b.power_c) && isequal(p.average,r.average) && isequal(seed,ref)
        Experiment.append_row(joinpath(ARGS[7],"timings.csv"),
            (;step=length(readlines_if_present(ARGS[7]))+parse(Int,split(basename(ARGS[5]),'-')[end])+1,
              hit=w.hits,dt,theta,passes=w.response.passes,
              lookup=x.time,full=y.time,lookup_bytes=x.bytes,full_bytes=y.bytes,
              lookup_compile=x.compile_time,full_compile=y.compile_time))
    end
    x.value
end

function readlines_if_present(path)
    file=joinpath(path,"steps.csv")
    isfile(file) ? readlines(file)[2:end] : String[]
end
