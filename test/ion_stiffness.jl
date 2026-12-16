# Split the *same* Helmholtz potential at a common equilibrium.
# No coefficient is fitted here and no gas state is advanced.
include("ion_published.jl")
import Titan.FreeEnergyEOS as F
import ForwardDiff as AD
using LinearAlgebra: dot

const TERMS=(:heavy,:electron,:internal,:occupation,:dissolution,
             :sphere,:repulsion,:ee,:ii,:ie)

# One concrete pair and one input layout avoid recompiling the
# nested free-energy derivatives for pure and mixed gas.
const VOLUMES=((0.,0.),ion_volumes())
has_penalty(v)=v!=(0.,0.)
gas_input(r)=shifted(r,r.T,r.rho,r.u)

# The volume penalty for close contacts is the final term of
# f_hs_bmcsl. Keep its density dependence, including bare protons.
function repulsion(m,h,he,hp,hep,hepp)
    p=F.DEFAULT_HSPAR
    volume(d)=π/6*(d*F.A_BOHR)^3
    v2=volume(p.dc_H2)
    eta=m*v2+h*volume(p.dc_H)+(he+hep+hepp)*volume(p.dc_He)+hp*v2/2
    p.ε_rep_eV*F.EV_ERG*(m+h+he)*eta^2
end

function plasma(T,ne)
    a=cbrt(3/(4π*ne))
    p=F.H_BAR*cbrt(3π^2*ne)
    (;rs=a/F.A_BOHR,ge=F.E_CHARGE^2/(a*K_BOLTZ*T),
      xr=p/(F.M_E*F.C_LIGHT),t=T*(2F.M_E*K_BOLTZ)/p^2)
end

function components(x,r,model,volumes)
    y=IE.inventory(x,r)
    T=r.T*exp(x[7])
    n=r.nH_tot*exp(x[8])
    kT=K_BOLTZ*T
    d,dp,hd,nn=(r.nD,r.nDp,r.nHD,r.nn)./r.nH_tot
    m,h,hp,hm,mp,he,hep,hepp,e=(y.m,y.h,y.hp,y.hm,y.mp,y.he,y.hep,y.hepp,y.e)
    ne=n*e
    nc=n*(e+h+m+he+hep+d+hd)
    (;rs,ge,xr,t)=plasma(T,ne)
    ee=e*F.f_ee_ksdt(rs,t,ge)
    z1=hp+hep+mp+dp
    ii=z1*F.f_ii_pc00(ge)+hepp*F.f_ii_pc00(ge*2*cbrt(4.))
    ie=z1*F.f_ie_pc00(ge,rs,xr,1.)+hepp*F.f_ie_pc00(ge,rs,xr,2.)
    electron=first(F.electron_f(ne,T;pairs=true))/(n*kT)
    gas=n.*(m+hd,h+d,he,hp+dp,hep,hepp)
    rep=repulsion(gas...)/(n*kT)
    sphere=F.f_hs_bmcsl(gas...,T)/(n*kT)-rep
    dissolve=nc*(hm*volumes[1]+mp*volumes[2])
    args=n.*(m,h,hp,he,hep,hepp)
    trace=(;nHm=n*hm,nH2p=n*mp,nD=n*d,nDp=n*dp,nHD=n*hd,hs=false,coulomb=false)
    bare=F.f_total(T,args...;trace...,n_n=n*nn)/(n*kT)
    atomic=F.f_nontrans_no_e(T,args...;trace...)/(n*kT)
    heavy=bare-electron-atomic
    p=F.DEFAULT_HSPAR
    shift(data,alpha)=F._lnZ_ideal(data,T)-F.lnZ_atom(data,T,nc,alpha^3)
    occupation=(m+hd)*nc*p.α_ub_H2^3*F.V_H2_UNIT+
               (h+d)*shift(F.HI_DATA,p.α_ub_H)+he*shift(F.HEI_DATA,p.α_ub_He)+
               hep*shift(F.HEII_DATA,p.α_ub_He)
    internal=atomic-occupation-mp*IE.logratio(T,model)
    [heavy,electron,internal,occupation,dissolve,sphere,rep,ee,ii,ie]
end

function split_response(r,model,volumes,state)
    x=state.x
    # A linear energy offset cancels in H_TT + g_T.
    ref=merge(r,(;u=0.))
    parts=z->components(z,ref,model,volumes)
    full=z->IE.potential(z,ref,model,volumes)
    g=AD.gradient(full,x)
    H=AD.hessian(full,x)
    A=AD.jacobian(z->vec(AD.jacobian(parts,z)),x)
    B=reshape(A,length(TERMS),8,8)
    D=AD.jacobian(parts,x)
    # The entropy row is d(-f_logT - f)=0. At equilibrium f_c=0,
    # so it contains the g_T and g_rho terms shown here.
    H[7,7]+=g[7]
    H[7,8]+=g[8]
    H[8,7]+=g[8]
    H[8,8]+=g[8]
    free=iszero(r.nHe) ? [1,2,3,7] : [1,2,3,5,6,7]
    function direction(j)
        v=zeros(8)
        v[j]=1.
        v[free]=-(H[free,free]\H[free,j])
        v
    end
    q=direction(4)   # change H₂⁺ per H nucleus at fixed density and entropy
    fixed=direction(8) # d/dlnρ with that fraction held fixed
    k=dot(q,H*q)
    drive=dot(q,H*fixed)
    slope=-drive/k
    relaxed=fixed+slope*q
    scale=g[8]
    held=dot(H[8,:],fixed)/scale
    loss=drive^2/(k*scale)
    gamma=dot(H[8,:],relaxed)/scale
    @assert k>0 && scale>0 && isapprox(gamma,state.gamma;rtol=0.,atol=1e-11)
    @assert abs(held-gamma-loss)<1e-11
    contributions=map(eachindex(TERMS)) do i
        b=copy(B[i,:,:])
        b[7,7]+=D[i,7]
        b[7,8]+=D[i,8]
        b[8,7]+=D[i,8]
        b[8,8]+=D[i,8]
        (;term=TERMS[i],pressure=D[i,8]/scale,stiffness=dot(q,b*q),
          coupling=dot(b[8,:],q),held=dot(b[8,:],fixed)/scale,
          gamma=dot(b[8,:],relaxed)/scale)
    end
    # The total coupling equals both q' H fixed and q' H e_rho
    # because q annihilates the other free rows. Only the latter
    # gives a pressure decomposition term by term.
    p=plasma(state.T,r.nH_tot*state.gas.e)
    summary=(;T=state.T,rho=r.rho,P=state.p,e=state.gas.e,H2p=2state.gas.mp,
            p.rs,p.ge,p.t,k,drive,scale,slope,held,loss,gamma)
    summary,contributions
end

function stiffness(levels,table,targets,out)
    mkdir(out)
    model=published(table,levels)
    function record(id,r,v,y)
        s,parts=split_response(r,model,v,y)
        Experiment.append_row(joinpath(out,"response.csv"),(;id...,s...))
        for a in parts
            Experiment.append_row(joinpath(out,"terms.csv"),(;id...,a...))
        end
    end
    for rs in (2.6,3.,4.),v in VOLUMES
        rho=3*M_H/(4π*(rs*A_BOHR)^3)
        for T in 12500.:125.:22500.
            r=pure_input(rho,T,0.)
            y=IE.solve(r,model;volumes=v,fixed_T=true)
            record((;step=0,kzone=0,radius=rs,T0=T,dissolve=has_penalty(v)),r,v,y)
        end
    end
    for line in readlines(targets)[2:end]
        r=target(line)
        r.k<=13 || continue
        for v in VOLUMES
            gas=gas_input(r)
            y=IE.solve(gas,model;volumes=v)
            record((;step=r.step,kzone=r.k,radius=0.,T0=r.T,dissolve=has_penalty(v)),gas,v,y)
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && stiffness(ARGS...)
