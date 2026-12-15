# One-entry memo for repeated ordinary (or frozen) IR residuals in
# cloud_ir_coupled.jl. This is a process-local experiment. The five
# band colours can supply identical primal inputs at a Newton point.
# A directional derivative and a request for stage history always
# execute the full transport. No reuse across Stream instances.
mutable struct IRTrialMemo
    source::Union{Nothing,CT.Field{Float64}}
    dt::Float64
    theta::Float64
    bath::Float64
    E::Vector{Float64}
    extinction::Vector{Float64}
    emission::Vector{Float64}
    scattering::Vector{Float64}
    corrected::Vector{Float64}
    pressure::CT.Pressure{Float64}
    requests::Int
    hits::Int
end

function IRTrialMemo(s)
    n=length(s.old.energy)
    IRTrialMemo(nothing,NaN,NaN,NaN,ntuple(_->zeros(n),5)...,CT.Pressure(s.geometry),0,0)
end

function transport!(s::Stream,E::AbstractVector{Float64},bath::Float64,dt::Float64,
                    theta::Float64,chi::Vector{Float64},q::Vector{Float64},
                    scattering::Vector{Float64},::Nothing)
    m=get!(s.scratch,IRTrialMemo) do
        IRTrialMemo(s)
    end::IRTrialMemo
    old=theta==0.5 ? s.old : s.midpoint
    m.requests+=1
    # An accepted stage replaces its source and clears s.source. In
    # between, the old field is read-only. Only this specialization
    # writes s.scratch[Float64] in the pinned driver. Duals have their
    # own buffers and accepted-stage outputs are independently owned.
    if old===m.source && s.source===old && isequal(dt,m.dt) &&
       isequal(theta,m.theta) && isequal(bath,m.bath) && isequal(E,m.E) &&
       isequal(chi,m.extinction) && isequal(q,m.emission) && isequal(scattering,m.scattering)
        s.calls+=1  # Count requests consistently with the reference.
        m.hits+=1
        copyto!(q,m.corrected)
        return s.scratch[Float64]::CT.Field{Float64},m.pressure
    end
    # Invalidate before a sweep can overwrite part of the scratch
    # and then fail. The second scatter pass modifies q in place.
    m.source=nothing
    copyto!(m.emission,q)
    out,p=invoke(transport!,NTuple{9,Any},s,E,bath,dt,theta,chi,q,scattering,nothing)
    copyto!(m.E,E)
    copyto!(m.extinction,chi)
    copyto!(m.scattering,scattering)
    copyto!(m.corrected,q)
    m.dt,m.theta,m.bath=dt,theta,bath
    m.pressure=p
    m.source=old
    out,p
end
