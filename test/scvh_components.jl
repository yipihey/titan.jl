# Compare pressure and gas energy at the same rho and T. Reuse the
# archived table reader and the authenticated native EOS row parser.
include("check_scvh_core.jl")
include("compare_ion_equilibrium.jl")
using Titan.Constants: M_H, M_HE, K_BOLTZ
using Titan.FreeEnergyEOS: eos_nonlte_dens, f_total
using ForwardDiff: derivative

function scvh_values(tab,T,P,method)
    col(i)=method==:linear ? SCVH.at(tab,log10(T),log10(P),i) : cubic(tab,T,P,i)
    (;a=col(2),b=col(3),rho=10^col(4),energy=10^col(6))
end

# Independent thermodynamic check at fixed composition. Differentiate
# F per original volume with respect to volume and log temperature.
function thermal_check(rho,T,d)
    @assert minimum(d)>=0
    u,p=eos_nonlte_dens(rho,T,d...)
    f=f_total(T,d...)
    pot=derivative(v->v*f_total(T,map(n->n/v,d)...),1.)
    heat=derivative(z->f_total(T*exp(z),d...),0.)
    (;u,p,dp=(p+pot)/p,du=(u*rho-(f-heat))/p)
end

function parts(out,r,P,X,method)
    (;step,k,T,rho)=r
    H,He=map(t->scvh_values(t,T,P,method),SCVH.tables())
    # SCVH number fractions include electrons, equations 33-37.
    # Neutral H and He here include their respective ground and excited states.
    Hplus=(1-H.a-H.b)/2
    He2=(1-He.a-2*He.b)/3
    nuclei=2*H.a+H.b+Hplus
    helium=He.a+He.b+He2
    h2,hp=2*H.a/nuclei,Hplus/nuclei
    hep,hepp=He.b/helium,He2/helium
    valid=minimum((H.a,H.b,Hplus,He.a,He.b,He2))>=0
    Experiment.append_row(joinpath(out,"populations.csv"),(;step,k,method,P,T,rho,X,h2,hp,hep,hepp,
        h_density=H.rho,he_density=He.rho,h_energy=H.energy,he_energy=He.energy,valid))
    valid || return
    function record(name,density,gas)
        check=thermal_check(density,T,gas)
        Experiment.append_row(joinpath(out,"eos.csv"),(;step,k,method,name,check...))
    end
    actual=(r.nH2,r.nH,r.nHp,r.nHe,r.nHep,r.nHepp)
    trace=(;r.nD,r.nDp,r.nHD,n_n=r.nn)
    u0,p0=eos_nonlte_dens(rho,T,actual...;trace...,r.cr_E_exc,r.cr_P_ub)
    @assert (u0,p0)==(r.u,r.p)
    u,p=eos_nonlte_dens(rho,T,actual...;trace...)
    Experiment.append_row(joinpath(out,"atomic.csv"),(;step,k,method,u0,p0,u,p))
    # Compare population changes with both elemental totals fixed.
    # Retain the native H₂ and H⁺ fractions and put residual H into atoms.
    nh=rho*X/M_H
    nhe=rho*(1-X)/M_HE
    hep0,hepp0=(r.nHep,r.nHepp)./(r.nHe+r.nHep+r.nHepp)
    for mask in 0:7
        m=iszero(mask&1) ? r.nH2 : nh*h2/2
        i=iszero(mask&2) ? r.nHp : nh*hp
        j,l=iszero(mask&4) ? (hep0,hepp0) : (hep,hepp)
        gas=(m,nh-2*m-i,i,nhe*(1-j-l),nhe*j,nhe*l)
        record(mask,rho,gas)
    end
    # Separate fluids at their tabulated densities. The pressure of
    # the common-volume mixture is compared in the analysis script.
    h=H.rho/M_H
    he=He.rho/M_HE
    record(:H,H.rho,(h*h2/2,h*(1-h2-hp),h*hp,0.,0.,0.))
    record(:He,He.rho,(0.,0.,0.,he*(1-hep-hepp),he*hep,he*hepp))
end

function components(dir,targets,cells,out)
    SCVH.DIR[]=dir
    rows=Dict((r.step,r.k)=>r for r in target.(readlines(targets)[2:end]))
    mkdir(out)
    for line in readlines(cells)[2:end]
        fields=split(line,',')
        fields[3]=="archive" || continue
        id=parse.(Int,fields[1:2])
        r=rows[Tuple(id)]
        rho,X,T,p,linear,cubic_pressure=parse.(Float64,fields[5:10])
        @assert (rho,T,p)==(r.rho,r.T,r.p)
        for (method,P) in ((:linear,linear),(:cubic,cubic_pressure))
            parts(out,r,P,X,method)
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && components(ARGS...)
