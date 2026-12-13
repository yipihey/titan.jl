"""The v1 collision-induced continuum, sampled at fixed frequencies."""
module CollisionInduced
using ..FermiDirac: pval
using ..Constants: H_PLANCK, K_BOLTZ, C_LIGHT, SIGMA_SB, EV_ERG
using ..PrimordialNet: _GL8_X, _GL8_W
using ..MultigroupRad: planck_frac_scaled

struct PairSpectrum
    temperature::Vector{Float64}
    k::Matrix{Float64}  # cm⁵ at node, temperature
    function PairSpectrum(t, k)
        length(t) == size(k,2) >= 2 && all(>(0),diff(t)) && first(t)>0 && all(isfinite,t) ||
            throw(ArgumentError("Invalid CIA temperature grid"))
        all(x->0<=x<Inf,k) || throw(ArgumentError("Invalid binary absorption"))
        new(t,k)
    end
end

struct Spectrum
    molecular::PairSpectrum
    helium::PairSpectrum
    atomic::PairSpectrum
end

# One concatenated frequency grid. The Rosseland integrand requires the
# same nodes as the other opacity sources. Line centres and the Planck
# integrals require their own nodes.
struct Projection
    spectrum::Spectrum
    transitions::Vector{Float64}
    first_line::Int
    groups::Vector{UnitRange{Int}}
    ν::Vector{Float64}
    dν::Vector{Float64}
end

function panels(lo,hi,width)
    breaks = sort!(unique!(clamp.([20.,100.,800.,10000.,20000.],lo,hi)))
    s,w = Float64[],Float64[]
    for (a,b) in zip(breaks,breaks[2:end])
        edges = range(a,b,length=ceil(Int,(b-a)/width)+1)
        for (x,y) in zip(edges,edges[2:end]), j in 1:8
            push!(s,x+(y-x)*_GL8_X[j])
            push!(w,(y-x)*_GL8_W[j])
        end
    end
    s,w
end

function project(load,pt,transitions;width=200.)
    lines = [tr.ν for tr in transitions]
    ν = vcat(pt.ν_nodes,lines)
    dν = zeros(length(ν))
    groups = UnitRange{Int}[]
    for g in 1:pt.ng
        # The HITRAN records have finite support. Split at the H₂–H
        # onset, Borysow join and upper limits before applying GL8.
        to_cm = EV_ERG/H_PLANCK/C_LIGHT
        s,w = panels(pt.lo_ev[g]*to_cm,pt.hi_ev[g]*to_cm,width)
        push!(groups,length(ν)+1:length(ν)+length(s))
        append!(ν,s .* C_LIGHT)
        append!(dν,w .* C_LIGHT)
    end
    Projection(load(ν ./ C_LIGHT),lines,length(pt.ν_nodes)+1,groups,ν,dν)
end

# Interpolate linearly in kelvin, matching archive/julia/ContinuumOpacity.jl.
# Outside the data use the endpoint coefficient, with zero temperature
# derivative. At a knot use the derivative on the warmer side.
@inline function bracket(p::PairSpectrum,T)
    t = p.temperature
    i = searchsortedlast(t,pval(T))
    i == 0 && return (1,zero(T))
    i == length(t) && return (i-1,one(T))
    (i,(T-t[i])/(t[i+1]-t[i]))
end

@inline brackets(s::Spectrum,T) = (bracket(s.molecular,T),bracket(s.helium,T),bracket(s.atomic,T))
@inline function coefficient(p::PairSpectrum,q,b)
    i,f = b
    (1-f)*p.k[q,i] + f*p.k[q,i+1]
end

"""True absorption per cm. Stimulated emission is already included in the tables."""
@inline function absorption(s::Spectrum,q,b,nH2,nHe,nH)
    nH2 * (nH2*coefficient(s.molecular,q,b[1]) + nHe*coefficient(s.helium,q,b[2]) +
           nH*coefficient(s.atomic,q,b[3]))
end

# Radiation and Planck means share the same gas-temperature Planck
# shape in PrimordialNet. Integrate over the actual spectral support
# but normalize over the full group, including its transparent part.
function mean(p::Projection,pt,g,T,b,nH2,nHe,nH)
    lo = pt.lo_ev[g]*EV_ERG/H_PLANCK
    kT = K_BOLTZ*T
    value = zero(T)
    for q in p.groups[g]
        ν = p.ν[q]
        B = (2H_PLANCK*ν^3/C_LIGHT^2)*exp(-H_PLANCK*(ν-lo)/kT)/(-expm1(-H_PLANCK*ν/kT))
        value += p.dν[q]*B*absorption(p.spectrum,q,b,nH2,nHe,nH)
    end
    xhi = isfinite(pt.hi_ev[g]) ? pt.hi_ev[g]*EV_ERG/kT : Inf
    norm = 4SIGMA_SB*T^4*planck_frac_scaled(pt.lo_ev[g]*EV_ERG/kT,xhi)
    4π*value/norm
end
end
