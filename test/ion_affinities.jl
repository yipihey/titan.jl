# Compare chemical potentials used by the rates to derivatives along
# the same reactions in the full thermal Helmholtz EOS. This compares
# constitutive laws at a common composition, not a test that CR is LTE.
include("ion_spectra.jl")
using Titan.FreeEnergyEOS: f_total

function adjusted_constants(model,T,args...)
    eq=Net.equilibrium_constants(T,args...)
    model.name in (:legacy,:oscillator) && return eq
    shift=log(Net.Zint_H2p(T)/IE.partition(T,model))
    # All reverse rates use the same change, including the scaled
    # radiative association law without the explicit binding exponential.
    merge(eq,(lnK_H2p=eq.lnK_H2p+shift,lnK_H2p_noexp=eq.lnK_H2p_noexp+shift))
end

excitation(T,model)=model.name===:legacy ? zero(T) :
    T*ForwardDiff.derivative(t->IE.logratio(t,model),T)

function reaction_potential(r,ref,model;excess=nothing)
    T=r.T
    (;nH2,nH,nHp,nHe,nHep,nHepp,ne,nD,nDp,nHD,nH_tot)=r.d
    (;nHm,nH2p)=r.ions
    @assert T>42.7
    logz=model.name===:legacy ? 0. : IE.logratio(T,model)
    function energy(y)
        a,b,c,d,e,f=y .* nH_tot
        mp=nH2p+d
        g=f_total(T,nH2+a,nH-2a-b-c-d,nHp+b-d,nHe-e,nHep+e-f,nHepp+f;
            nHm=nHm+c,nH2p=mp,nD,nDp,nHD,n_n=ref.nn)
        if excess!==nothing
            # Reconstruct the free electrons from the displaced charge,
            # independently of the Newton electron coordinate.
            ne_trial=nHp+b-d+nHep+e-f+2*(nHepp+f)+mp+nDp-(nHm+c)
            nc=ne_trial+(nH-2a-b-c-d)+(nH2+a)+(nHe-e)+(nHep+e-f)+nD+nHD
            g+=excess(T,nc,nHm+c,mp)
        end
        (g/(K_BOLTZ*T)-mp*logz)/nH_tot
    end
    energy
end

function kinetic_affinity(r,eq)
    (;nH2,nH,nHp,nHe,nHep,nHepp,ne)=r.d
    (;nHm,nH2p)=r.ions
    rates=SVector(log(nH2/nH^2)+eq.lnK_H2,log(nHp*ne/nH)-eq.lnK_H,
        log(nHm/(nH*ne))+eq.lnK_Hm,log(nH2p/(nH*nHp))+eq.lnK_H2p,
        log(nHep*ne/nHe)-eq.lnK_He1,log(nHepp*ne/nHep)-eq.lnK_He2)
    rates
end

function agreement(r,ref,model)
    (;nH2,nH,nHp,nHe,nHep,nHepp,ne,nH_tot)=r.d
    (;nHm,nH2p)=r.ions
    energy=reaction_potential(r,ref,model)
    mu=ForwardDiff.gradient(energy,zero(SVector{6,Float64}))
    eq=adjusted_constants(model,r.T,nH2,nH,nHp,nHe,nHep,nHepp,ne)
    delta=mu-kinetic_affinity(r,eq)
    @assert all(isfinite,delta)
    # Verify both ion directions using direct values of f_total.
    # Scale the stencil by the smaller reactant/product to avoid
    # crossing an abundance boundary even for trace H⁻.
    function error(i,amount)
        dy=setindex(zero(mu),amount/(128nH_tot),i)
        fd=(8*(energy(dy)-energy(-dy))-(energy(2dy)-energy(-2dy)))/(12dy[i])
        abs(fd-mu[i])
    end
    (;mu_m=delta[1],mu_p=delta[2],mu_hm=delta[3],mu_mp=delta[4],
      mu_he1=delta[5],mu_he2=delta[6],fd_hm=error(3,min(nHm,nH,ne)),
      fd_mp=error(4,min(nH2p,nH,nHp)))
end
