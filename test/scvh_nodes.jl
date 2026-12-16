# Direct comparison at the native SCVH nodes bracketing the hot samples.
# No interpolation and no mixture. The native pressure labels the
# reference, while Titan is called with density and temperature only.
include("scvh_components.jl")
using Titan.FreeEnergyEOS: eos_lte

function response(rho,T,X)
    solve(lr,lt)=eos_lte(rho*exp(lr),T*exp(lt);X,Y=1-X)
    a=solve(0.,0.)
    @assert a.ok
    # Symmetric derivative at two spacings with the leading error removed.
    # A fourth-order stencil balances subtraction and truncation at eps^0.2.
    h=eps()^0.2
    function slopes(dir)
        sample(z)=dir===:rho ? solve(z,0.) : solve(0.,z)
        b,c,d,e=map(sample,(-2h,-h,h,2h))
        @assert b.ok && c.ok && d.ok && e.ok
        slope(f)=(8*(f(d)-f(c))-(f(e)-f(b)))/(12h)
        slope(r->r.P)/a.P,slope(r->r.e)*rho/a.P
    end
    rp,ru=slopes(:rho)
    tp,tu=slopes(:T)
    gamma_fd=rp+tp*(1-ru)/tu
    (;pressure=a.P,energy=a.e+u_offset(X),cv=a.cV,entropy_cv=a.cVs,gamma=a.Γ1,grad=a.∇ad,
      h2=a.fH2,hp=a.xHp,hep=a.xHep,hepp=a.xHepp,chi_r=a.χρ,chi_t=a.χT,
      maxwell=a.dedρ*rho^2/a.P+a.χT-1,
      fd=max(abs(rp-a.χρ),abs(tp-a.χT),abs(ru-a.dedρ*rho^2/a.P),
             abs(tu-a.cV*T*rho/a.P),abs(gamma_fd-a.Γ1)))
end

function nodes(dir,out)
    SCVH.DIR[]=dir
    mkdir(out)
    for (element,tab) in zip((:H,:He),SCVH.tables()), (i,t) in enumerate(tab.logT)
        4.18<=t<=4.74 || continue
        X=element===:H ? 1. : 0.
        for (j,p) in enumerate(tab.logP[i])
            9.6<=p<=11.6 || continue
            a,b,r,s,e,rt,rp,st,sp,ad=tab.cols[i][j,:]
            rho=10^r
            T=10^t
            base=(;element,t,p)
            scvh=(rho=rho,P=10^p,u=10^e,cV=10^s*(st-sp*rt/rp),gamma1=1/(rp+rt*ad),ad)
            state=response(rho,T,X)
            Experiment.append_row(joinpath(out,"native.csv"),(;base...,scvh...,state...))
            # Some rounded helium rows imply a negative He++ concentration.
            # Record those explicitly, without altering the table or Titan.
            h,hp,he,hep,hepp=if X==1
                z=2*rho/M_H/(1+3a+b)
                (z*b,z*(1-a-b)/2,0.,0.,0.)
            else
                z=3*rho/M_HE/(1+2a+b)
                (0.,0.,z*a,z*b,z*(1-a-2b)/3)
            end
            gas=(X==1 ? 2*rho/M_H*a/(1+3a+b) : 0.,h,hp,he,hep,hepp)
            minimum(gas)>=0 || continue
            y=thermal_check(rho,T,gas)
            # Additive decomposition at exactly the same populations.
            # All four evaluations are offline, never a choice of runtime physics.
            for coulomb in (false,true), hs in (false,true)
                u,pressure=eos_nonlte_dens(rho,T,gas...;coulomb,hs)
                Experiment.append_row(joinpath(out,"terms.csv"),
                    (;base...,coulomb,hs,pressure,energy=u+u_offset(X),y.dp,y.du))
            end
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && nodes(ARGS...)
