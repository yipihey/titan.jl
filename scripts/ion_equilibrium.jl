"""Local chemical equilibrium at conserved gas energy or fixed T using Titan's Helmholtz EOS.

This module operates only on copies of number densities. It neither reads nor
writes a simulation state. All concentrations are numbers per hydrogen nucleus.
"""
module IonEquilibrium

using Titan
using Titan.Constants: K_BOLTZ
using Titan.FreeEnergyEOS: f_total, eos_nonlte_dens
using Titan.PrimordialNet: Zint_H2p
using LinearAlgebra
using ForwardDiff

# Column order is Hp, H2, Hm, H2p, Hep, Hepp, log(T/T0), log(n/n0).
# Differentiate in concentration, then Newton-step in log concentration.
# Thus a very small abundance cannot hide a chemical-potential mismatch.
struct Spectrum
    name::Symbol
    levels::Vector{Tuple{Float64,Float64}}
end
Spectrum(name)=Spectrum(name,Tuple{Float64,Float64}[])

function partition(T,model)
    model.name===:oscillator && return Zint_H2p(T)
    if model.name===:original || model.name===:omitted
        # f_total includes spin 2 in translation and a rotor in f_int.
        return 2*max(T/42.7,one(T))
    end
    isempty(model.levels) && error("No levels for $(model.name)")
    sum(g*exp(-e/(K_BOLTZ*T)) for (e,g) in model.levels)
end

function logratio(T,model)
    model.name in (:original,:omitted) && return zero(T)
    log(partition(T,model)/(2*max(T/42.7,one(T))))
end

function inventory(x,r)
    hp,m,hm,mp,hep,hepp=x
    h=1-r.nHD/r.nH_tot-hp-2m-hm-2mp
    he=(r.nHe+r.nHep+r.nHepp)/r.nH_tot-hep-hepp
    e=hp+hep+2hepp+mp+r.nDp/r.nH_tot-hm
    (;h,hp,m,hm,mp,he,hep,hepp,e)
end

# Replay the same neutral H₂ spectrum in both EOS evaluations. Older
# targets predate selectable spectra and use the solver's default.
eos_options(r)=hasproperty(r,:par) ? (;par=r.par) : (;)

function potential(x,r,model,volumes=nothing)
    (;h,hp,m,hm,mp,he,hep,hepp,e)=inventory(x,r)
    T=r.T*exp(x[7])
    scale=exp(x[8])
    n=r.nH_tot*scale
    f=f_total(T,n*m,n*h,n*hp,n*he,n*hep,n*hepp;
              nHm=n*hm,nH2p=n*mp,nD=scale*r.nD,nDp=scale*r.nDp,
              nHD=scale*r.nHD,n_n=scale*r.nn,eos_options(r)...)
    # The saved specific energy is fixed under the density derivative.
    # The log-T gradient is (U_target - U)/(n kT), log-n gives P/(n kT).
    value=(f/n-r.u*r.rho/r.nH_tot)/(K_BOLTZ*T)-mp*logratio(T,model)
    volumes===nothing && return value
    # Dimensionless per H nucleus. Retain the density dependence
    # when differentiating with respect to the log compression.
    nc=n*(e+h+m+he+hep)+scale*(r.nD+r.nHD)
    value+nc*(hm*volumes[1]+mp*volumes[2])
end

# Cross-check the differentiated free energy against Titan's separate
# pressure and energy evaluation, including the excitation correction.
function material(x,r,model,volumes=nothing)
    (;h,hp,m,hm,mp,he,hep,hepp,e)=inventory(x,r)
    T=r.T*exp(x[7])
    @assert iszero(x[8]) && T>42.7
    n=r.nH_tot
    u,p=eos_nonlte_dens(r.rho,T,n*m,n*h,n*hp,n*he,n*hep,n*hepp;
        nHm=n*hm,nH2p=n*mp,nD=r.nD,nDp=r.nDp,nHD=r.nHD,n_n=r.nn,eos_options(r)...)
    if volumes!==nothing
        nc=n*e+n*h+n*m+n*he+n*hep+r.nD+r.nHD
        p+=K_BOLTZ*T*nc*(n*hm*volumes[1]+n*mp*volumes[2])
    end
    extra=T*ForwardDiff.derivative(t->logratio(t,model),T)
    (;T,p,u=u+n*mp*K_BOLTZ*T*extra/r.rho,extra)
end

function seed(r,model)
    n=r.nH_tot
    # Small, positive initial guesses only. The step acceptance test
    # checks the full chemical gradient even at very low concentration.
    a=model.name===:omitted ? 0. : sqrt(eps(Float64))*min(r.nHp,r.nH)/n
    [r.nHp/n,r.nH2/n,a,a,r.nHep/n,r.nHepp/n,0.,0.]
end

function admissible(x,r,active)
    all(i->isfinite(x[i]) && x[i]>0,active) || return false
    (;h,he,e)=inventory(x,r)
    pure=iszero(r.nHe+r.nHep+r.nHepp)
    (pure ? iszero(he) && iszero(x[5]) && iszero(x[6]) : he>0) &&
        min(h,e)>0 && isfinite(x[7]) && isfinite(exp(x[7])) && exp(x[7])>0
end

function solve(r,model; helium=true, initial=seed(r,model), tol=1e-11, volumes=nothing,
               fixed_T=false, fixed_mp=false)
    x=copy(initial)
    active=model.name===:omitted ? [1,2] : [1,2,3,4]
    if fixed_mp
        fixed_T && model.name!==:omitted && x[4]>0 ||
            throw(ArgumentError("A constrained H₂⁺ scan needs fixed T and positive H₂⁺"))
        pop!(active)  # Hold the chosen ion concentration per H nucleus.
    end
    helium && r.nHe+r.nHep+r.nHepp>0 && append!(active,(5,6))
    fixed_T && !iszero(x[7]) && throw(ArgumentError("Fixed T requires a zero log temperature shift"))
    vars=fixed_T ? active : [active;7]
    @assert iszero(x[8]) && admissible(x,r,active)
    @assert model.name!==:omitted || iszero(x[3]) && iszero(x[4])
    f=y->potential(y,r,model,volumes)
    for iter in 0:60
        g=ForwardDiff.gradient(f,x)
        err=norm(g[vars],Inf)
        isfinite(err) || error("Nonfinite equilibrium gradient")
        H=ForwardDiff.hessian(f,x)
        if err<=tol
            # Stability of the mixture at fixed T, followed by the
            # equilibrium heat capacity after eliminating its composition.
            c=cholesky(Symmetric(H[active,active]))
            # A constrained extremum need not be a physical equilibrium.
            # Expose only the scan coordinates and pressure, never a
            # thermodynamic state for use as equilibrium gas.
            fixed_mp && return (;x,err,p=g[8]*r.nH_tot*K_BOLTZ*r.T)
            v=H[active,7]
            # The derivative of the thermal normalization contributes
            # -g[7] even at a chemical minimum if U differs from U_target.
            cv=dot(v,c\v)-H[7,7]
            fixed_T && (cv-=g[7])  # g[7] vanishes in the energy-constrained solve.
            w=H[active,8]
            chi_T=1+(H[8,7]-dot(w,c\v))/g[8]
            chi_rho=1+(H[8,8]-dot(w,c\w))/g[8]
            gamma=chi_rho+g[8]*chi_T^2/cv
            state=material(x,r,model,volumes)
            scale=r.nH_tot*K_BOLTZ*state.T
            @assert cv>0 && state.p>0
            return (;x,iter,err,cv,chi_T,chi_rho,gamma,gas=inventory(x,r),state...,
                    pressure_error=g[8]-state.p/scale,
                    energy_error=(state.u-r.u)*r.rho/scale)
        end
        # Use logarithmic increments to avoid clipping species. Halve
        # only until the feasible point reduces the nonlinear defect.
        J=H[vars,vars]
        J[:,eachindex(active)].*=transpose(x[active])
        step=J\g[vars]
        a=1.
        while true
            y=copy(x)
            y[active].*=exp.(-a.*step[eachindex(active)])
            fixed_T || (y[7]-=a*step[end])
            y==x && error("Equilibrium stalled at $err for $(model.name)")
            if admissible(y,r,active) && norm(ForwardDiff.gradient(f,y)[vars],Inf)<err
                x=y
                break
            end
            a/=2
        end
    end
    error("No equilibrium convergence in 60 updates")
end

end
