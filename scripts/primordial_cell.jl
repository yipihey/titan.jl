"""One isochoric backward Euler chemistry step, with prescribed gas
temperature and continuum. This is a local verification driver for the
primordial network. It does not advance the radiation or hydrodynamics.
"""
module PrimordialCell

import ..HydrogenInventory as HI
import ..MolecularInventory as MI
import Titan.PrimordialNet as Net
using Titan.ModelAtom: solve_cr_triplet
using Titan.Constants: K_BOLTZ
using Titan.FreeEnergyEOS: eos_nonlte_dens
using Titan.Residuals: planck_group_fracs!
using StaticArrays

# The two positive helium stages need their individual gross losses.
atoms(args...;kw...) = solve_cr_triplet(args...;kw...,need_opac=false)
densities(d) = SVector(d.nH,d.ne,d.nH2,d.nHp,d.nD,d.nDp,d.nHD,d.nHe,d.nHep,d.nHepp)
ion_pair(a) = (;a.nHm,a.nH2p)

function atomic_state(T,d,E,pt,cols,width,eq)
    columns = (cols[1],cols[2]+width*d.nHe,cols[3]+width*d.nHep)
    HI.atom(T,d,E,pt,columns,width,d.nH,d.ne,d.nH2,d.nHp,eq,atoms)
end

atomic_energy(cr) = cr.H.E_exc+cr.He1.E_exc+cr.He2.E_exc
atomic_pressure(cr) = cr.H.P_ub+cr.He1.P_ub+cr.He2.P_ub

# Use the same explicit molecular inventories in the EOS and the rates.
function gas(rho,T,d,ions,nn,excitation,unbounding;neutral_reference=false)
    energy,pressure=eos_nonlte_dens(rho,T,d.nH2,d.nH,d.nHp,d.nHe,d.nHep,d.nHepp;
        nHm=ions.nHm,nH2p=ions.nH2p,nD=d.nD,nDp=d.nDp,nHD=d.nHD,n_n=nn,
        cr_E_exc=excitation,cr_P_ub=unbounding,neutral_reference)
    (;energy,pressure)
end

"""Gas energy and pressure of a given inventory, independent of rate history."""
function thermo(x,cols,d,ions,nn;neutral_reference=false)
    (;T,E,pt,rho)=x
    eq=Net.equilibrium_constants(T,d.nH2,d.nH,d.nHp,d.nHe,d.nHep,d.nHepp,d.ne)
    cr=atomic_state(T,d,E,pt,cols,x.interval[3],eq)
    gas(rho,T,d,ions,nn,atomic_energy(cr),atomic_pressure(cr);neutral_reference)
end

function at_temperature(x,T)
    b=similar(x.b,typeof(T))
    planck_group_fracs!(b,T,x.pt.ng,x.pt.edges_ev)
    merge(x,(;T,b))
end

# The supplied columns end at the shell's outer face. Include its
# contribution once, evaluated at the trial composition.
# The default uses the full shell, as in the evolution residual. An
# offline quadrature can keep the overlying and local columns separate.
function residual(x,cols,prior,y,equilibrium=Net.equilibrium_constants;column=+,both_endpoints=false)
    (;T,E,b,pt,interval) = x
    dt,outer,width = interval
    old = x.d
    h,e,m,p,D,dp,hd,he,i,j = y
    d = merge(old,(;nH=h,ne=e,nH2=m,nHp=p,nD=D,nDp=dp,nHD=hd,
                    nHe=he,nHep=i,nHepp=j,xD=D/old.nD_tot,xH=h/old.nH_tot))
    eq = equilibrium(T,m,h,p,he,i,j,e)
    stage = (;dt,prior.nHm,prior.nH2p)
    S = typeof(h)
    a = Net._molecular_intermediates(T,d,h,e,eq,E,b,pt,true,S,stage)
    q = Net._neutral_h2(T,d,h,e,eq,E,pt,column(outer,width*m),a.Btot,S)
    cr = atomic_state(T,d,E,pt,cols,width,eq)
    r = Net._deuterium_rates(T,D,dp,hd,d.nD_tot,a.k56_revden,h,p,m,e,
                              eq,a,q,cr.H.S_eff,cr.H.α_eff_ne,E,pt,S)
    ions = HI.ion_source(T,h,e,p,a,eq)
    molecular = a.R_H2_Hm+a.R_H2_H2p+q.R_H2_3b+q.R_H2_lw-r.R_fr-r.R_nx
    positive = cr.H.net_ion-r.R_cx+r.R_fr+ions.net

    # Six differential balances and H, charge, D and He constraints.
    # For positive hydrogen, evolve p + n(H₂⁺). Association, conversion
    # and charge transfer cancel exactly from this sum at any timestep.
    raw = SVector(h+p+2m+a.nHm+2a.nH2p+hd-d.nH_tot,
                  e+a.nHm-(p+i+2j+dp+a.nH2p),
                  (m-old.nH2)/dt-molecular,
                  ((p-old.nHp)+(a.nH2p-prior.nH2p))/dt-positive,
                  D+dp+hd-d.nD_tot,
                  (dp-old.nDp)/dt-r.dp,
                  (hd-old.nHD)/dt-r.hd,
                  he+i+j-d.nHe_tot,
                  (i-old.nHep)/dt-(cr.He1.net_ion-cr.He2.net_ion),
                  (j-old.nHepp)/dt-cr.He2.net_ion)
    # Use magnitudes of the history terms and gross losses to measure
    # backward error. A BDF history can be negative even for positive
    # physical states. Its signed value belongs in raw above.
    sm = abs(old.nH2)/dt + a.R_da+a.R_ctr+q.R_3b_neu*q.nH_mol^2+q.ke_d*e*m+
         (q.c_lw_eff*E[pt.g_lw]+Net.hd_k52(T)*dp+Net.hd_k54(T)*D)*m
    sp = (abs(old.nHp)+abs(prior.nH2p))/dt + ions.loss + cr.H.α_eff_ne*p +
         Net.hd_k50(T)*D*p + Net.hd_k53(T)*hd*p
    sdp = abs(old.nDp)/dt + (Net.hd_k51(T)*h+Net.hd_k52(T)*m+cr.H.α_eff_ne)*dp
    shd = abs(old.nHD)/dt + (Net.hd_k53(T)*p+Net.hd_k55(T)*h+q.c_lw_eff*E[pt.g_lw])*hd +
          a.k56*a.k56_revden + q.R_3b_neu*Net._xexp(a.lnK_HD,hd)
    si = abs(old.nHep)/dt + cr.He1.α_eff_ne*cr.He2.n_lev[1] + cr.He2.S_eff*i
    sj = abs(old.nHepp)/dt + cr.He2.α_eff_ne*j
    # In a forming species the new abundance can be many orders larger
    # than the history. Include its storage term when measuring the
    # componentwise backward error of a two-stage solve. Retain the
    # original one-sided norm for archived backward Euler comparisons.
    if both_endpoints
        sm += m/dt
        sp += (p+a.nH2p)/dt
        sdp += dp/dt
        shd += hd/dt
        si += i/dt
        sj += j/dt
    end
    scales = SVector(d.nH_tot,e+a.nHm,sm,sp,d.nD_tot,sdp,shd,d.nHe_tot,si,sj)
    all(v->isfinite(v) && v>0,scales) || throw(MI.InvalidKineticScale())
    (;d,ions=a,raw,scales,scale=sm,defects=raw ./ scales,
      atomic=(H=cr.H.net_ion,He1=cr.He1.net_ion,He2=cr.He2.net_ion,
              D=cr.H.S_eff*D-cr.H.α_eff_ne*dp),
      gross=(H=(cr.H.S_eff*h,cr.H.α_eff_ne*p),
             He1=(cr.He1.S_eff*he,cr.He1.α_eff_ne*cr.He2.n_lev[1]),
             He2=(cr.He2.S_eff*i,cr.He2.α_eff_ne*j),
             D=(cr.H.S_eff*D,cr.H.α_eff_ne*dp)),
      excitation=atomic_energy(cr),unbounding=atomic_pressure(cr))
end

# For a shell of fixed mass carry out pressure work with exactly the
# same mean pressure as in its face force. dv is the signed change
# in specific volume. The fixed-volume tests omit both work fields.
struct PressureWork
    energy::Float64
    nn::Float64
    p0::Float64
    dv::Float64
    neutral_reference::Bool
end
PressureWork(energy,nn,p0,dv)=PressureWork(energy,nn,p0,dv,false)
energy_balance(u,p,target::NamedTuple) = u-target.energy
# Round the work-adjusted target once on the same energy lattice as
# the EOS. The difference of two stored energies can otherwise miss a
# nonrepresentable work increment even at a converged temperature.
energy_balance(u,p,target::PressureWork) =
    u-muladd(-(target.p0+p)/2,target.dv,target.energy)

# The reaction field is held externally. Transport and radiative
# energy exchange are excluded.
# Use the input thermal scale, which stays positive even for bound gas
# with zero or negative energy in the adopted reference convention.
function thermal_residual(x,cols,prior,y,target)
    T=y[11]
    r=residual(at_temperature(x,T),cols,prior,y[SVector{10}(1:10)];both_endpoints=true)
    neutral_reference=target isa PressureWork && target.neutral_reference
    (;energy,pressure)=gas(x.rho,T,r.d,r.ions,target.nn,r.excitation,r.unbounding;neutral_reference)
    defect=energy_balance(energy,pressure,target)*x.rho/(r.d.nH_tot*K_BOLTZ*x.T)
    (;r...,T,energy,pressure,raw=SVector(r.raw...,defect),
      scales=SVector(r.scales...,one(T)),defects=SVector(r.defects...,defect))
end

function validate(x,cols,prior,tol)
    d = x.d
    h,e,m,p,D,dp,hd,he,i,j = densities(d)
    hm,mp = prior.nHm,prior.nH2p
    dt,outer,width = x.interval
    all(v->isfinite(v) && v>0,(dt,width,x.T,tol,d.nH_tot,d.nHe_tot,d.nD_tot)) ||
        throw(ArgumentError("Invalid step, temperature, tolerance or reservoir"))
    all(v->isfinite(v) && v>=0,(cols...,outer,hm,mp,densities(d)...,x.E...)) ||
        throw(ArgumentError("Invalid concentrations, columns or radiation field"))
    length(cols)==3 && length(x.E)==length(x.b)==x.pt.ng && 1<=x.pt.g_lw<=x.pt.ng ||
        throw(DimensionMismatch("Expected three atomic columns and an LW group"))
    # A prior stage must meet the default inventory accuracy even when
    # its caller asks for a looser local reaction tolerance.
    for (a,b) in ((h+p+2m+hm+2mp+hd,d.nH_tot),(e+hm,p+i+2j+dp+mp),
                  (D+dp+hd,d.nD_tot),(he+i+j,d.nHe_tot))
        isapprox(a,b;rtol=64eps()) || throw(ArgumentError("Unbalanced initial inventory"))
    end
end

"""Advance one closed cell. The first call needs explicit old molecular
ion densities in cm⁻³. Pass result.d and ion_pair(result.ions) to the
next stage. Inputs are checked independently of the stopping tolerance.
"""
function advance(x,cols,prior;start=densities(x.d),tol=64eps(),column=+)
    validate(x,cols,prior,tol)
    MI.invert(y->residual(x,cols,prior,y;column),SVector{10}(start),tol)
end

end
