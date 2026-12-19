"""Local primordial hydrogen kinetics with H⁻ and H₂⁺ in steady state.

Use the same atomic occupations, chemical potentials and molecular rates
as the conditional probe. Fixed T, incident continuum, He and D populations.
Requires molecular_inventory.jl in the parent module.
"""
module HydrogenInventory

import ..MolecularInventory as MI
import Titan.PrimordialNet as Net
using Titan.ModelAtom: solve_cr_triplet_thermo
using StaticArrays

function atom(T,d,E,pt,columns,width,h,e,m,p,eq,solve_atoms=solve_cr_triplet_thermo)
    # The primordial branch of eval_eos_cr, with the supplied conserved
    # neutral and electron densities. Include the trial shell in N(H).
    outer,he1,he2 = columns
    par = Net.DEFAULT_HSPAR
    a,b = par.α_ub_H^3,par.α_ub_He^3
    nc = e+h+m+d.nHe+d.nHep
    _,μH,μp,μHe,μHep,μHepp,μe = eq.dμ
    dh = Net.lnZ_atom(Net.HI_DATA,T,nc,a)-eq.lnZH_id
    dhe = Net.lnZ_atom(Net.HEI_DATA,T,nc,b)-eq.lnZHe_id
    dhep = Net.lnZ_atom(Net.HEII_DATA,T,nc,b)-eq.lnZHep_id
    solve_atoms(T,e,h,p,d.nHe,d.nHep,d.nHepp,E,pt.ng,pt.edges_ev;
        dr=width,N_col_H=outer+h*width,N_col_He1=he1,N_col_He2=he2,nc,
        α3_H=a,α3_He=b,dmu_H=(μH+dh)-μp-μe,dmu_He2=(μHep+dhep)-μHepp-μe,
        dmu_He1=(μHe+dhe)-(μHep+dhep)-μe-nc*b*Net.HEII_DATA[1][3])
end

# The sum of H⁺ and H₂⁺ is unaffected by transfer between them.
# Only mutual neutralization and dissociative recombination change
# that sum through this part of the network.
function ion_source(T,h,e,p,ions,eq)
    mn = Net.k_hm_mutneut(T)
    dr = Net.k_h2p_dr(T)
    neutralize = mn*(ions.nHm*p-Net._scx(eq.lnK_H-eq.lnK_Hm,h,h))
    recombine = dr*(ions.nH2p*e-Net._scx(eq.lnK_H-eq.lnK_H2p,h,h))
    (;net=-neutralize-recombine,loss=mn*ions.nHm*p+dr*ions.nH2p*e)
end

function residual(x,cols,y,with_molecules)
    (;T,d,E,b,pt,interval) = x
    h,e,m,p = y
    dt,_,width = interval
    trial = merge(d,(;nHp=p))
    q = MI.coupled(T,trial,E,b,pt,interval...,SVector(h,e,m))
    eq = Net.equilibrium_constants(T,m,h,p,d.nHe,d.nHep,d.nHepp,e)
    cr = atom(T,d,E,pt,cols,width,h,e,m,p,eq)
    # H₂⁺ stationarity cancels radiative association, H⁻ conversion
    # and charge transfer against dissociative recombination.
    ion = ion_source(T,h,e,p,q.ions,eq)
    molecular = ion.net
    fr,_ = Net._hd_exchange(T,d.nD,d.nDp,d.nHD,h,p,m)
    cx = Net.hd_k50(T)*d.nD*p-Net.hd_k51(T)*d.nDp*h
    base = cr.net_ion_H-cx+fr
    net = with_molecules ? base+molecular : base
    loss = with_molecules ? ion.loss : zero(p)
    scale = d.nHp/dt + loss + cr.α_eff_ne_H*p +
            Net.hd_k50(T)*d.nD*p + Net.hd_k53(T)*d.nHD*p
    isfinite(scale) && scale>0 || error("Invalid proton loss scale")
    raw = SVector(q.raw[1]+(p-d.nHp)/d.nH,q.raw[2]-(p-d.nHp)/d.ne,
                  q.raw[3],(p-d.nHp)/dt-net)
    defects = raw ./ SVector(1.,1.,q.scale,scale)
    (;h,e,m,p,q.ions,raw,defects,q.scale,proton_scale=scale,base,molecular,cr)
end

function solve(x,cols;with_molecules=true,tol=64eps(),start=nothing)
    d = x.d
    all(t -> isfinite(t) && t>0,(tol,x.T,d.nH,d.ne,d.nH2,d.nHp,x.interval[1],x.interval[3])) ||
        throw(ArgumentError("Invalid hydrogen response inputs"))
    all(t -> isfinite(t) && t>=0,(cols...,x.interval[2])) ||
        throw(ArgumentError("Invalid shielding column"))
    length(x.E)==length(x.b)==x.pt.ng && 1<=x.pt.g_lw<=x.pt.ng ||
        throw(DimensionMismatch("Expected radiation with a Lyman–Werner group"))
    y = SVector{4}(something(start,(d.nH,d.ne,d.nH2,d.nHp)))
    MI.invert(z->residual(x,cols,z,with_molecules),y,tol)
end

end
