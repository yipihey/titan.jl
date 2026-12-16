"""Closed-cell continuum exchange with conserved H⁻ and H₂⁺ populations.
No spatial transport or H₂ line exchange. Gas plus continuum energy
has an independent equation so stiff exchange cancels analytically.
"""
module IonExchange
import ..PrimordialCell as Cell
import ..PrimordialTR as TR
import ..MolecularInventory as MI
import Titan.PrimordialNet as Net
using Titan.Residuals: _molecular_ir
using Titan.Constants: C_LIGHT, K_BOLTZ, EV_ERG, H_PLANCK
using Titan.MultigroupOpacity: eval_multigroup_opacity!
using StaticArrays

function emissivity(x,cols,d,ions,ot;line_background=nothing)
    (;T,rho,E,b,pt)=x
    dt,column,width=x.interval
    eq=Net.equilibrium_constants(T,d.nH2,d.nH,d.nHp,d.nHe,d.nHep,d.nHepp,d.ne)
    shell=(cols[1],cols[2]+width*d.nHe,cols[3]+width*d.nHep)
    cr=Cell.HI.atom(T,d,E,pt,shell,width,d.nH,d.ne,d.nH2,d.nHp,eq,Cell.solve_cr_triplet)
    nc=d.ne+d.nH+d.nH2+d.nHe+d.nHep
    alpha=Net.DEFAULT_HSPAR.α_ub_H^3
    dz=Net.lnZ_atom(Net.HI_DATA,T,nc,alpha)-eq.lnZH_id
    lnK_Hm1=eq.lnK_Hm1_noexp-dz-nc*alpha*Net.HI_DATA[1][3]
    κ=similar(b)
    χ=similar(b)
    planck=similar(b)
    scattering=similar(b)
    emission=similar(b)
    eval_multigroup_opacity!(χ,planck,κ,emission,
        rho,T,E,b,d.nH,d.nHp,d.nH2,d.nHe,d.nHep,d.nHepp,d.ne,ions.nHm,ot;
        X=d.nH_tot*Net.M_H/rho,Y=d.nHe_tot*Net.M_HE/rho,
        N_H2_col=column+width*d.nH2,lnK_Hm1,cr_trip=cr,sig_s_out=scattering,line_background)
    # H2 is treated by a separate transfer. Only HD belongs here.
    g=pt.g_ir
    hd,mol=_molecular_ir(T,d,d.ne,E[g],b[g],false,true)
    bound=cr.H.Λ_bb_g.+cr.He1.Λ_bb_g.+cr.He2.Λ_bb_g
    bound[g]+=hd
    (;emission,κ,bound,χ,planck,scattering,mol)
end

function residual(x,cols,history,target,ot,y,::Val{G}) where G
    E=SVector{G}(ntuple(j->y[11+j],G))
    a=merge(x,(;E))
    r=Cell.thermal_residual(a,cols,TR.ion_pair(history),SVector{11}(ntuple(j->y[j],11)),target)
    T=r.T
    rates=emissivity(Cell.at_temperature(a,T),cols,r.d,r.ions,ot)
    dt=x.interval[1]
    emitted=dt*x.rho.*rates.emission
    absorbed=dt*x.rho*C_LIGHT.*rates.κ.*E
    lines=dt.*rates.bound
    delta=E.-x.E
    total=r.raw[11]+sum(delta)/(r.d.nH_tot*K_BOLTZ*x.T)
    rad=delta.+absorbed.-emitted.-lines
    scale=E.+x.E.+abs.(absorbed).+abs.(emitted).+abs.(lines)
    all(t->0<t<Inf,scale) || throw(MI.InvalidKineticScale())
    raw=SVector(setindex(r.raw,total,11)...,rad...)
    scales=SVector(r.scales...,scale...)
    (;r...,raw,scales,defects=raw./scales,E,emitted,absorbed,lines,rates)
end

# Resolve positive sources and sinks separated by many orders of
# magnitude in one log-density direction. The original dimensioned
# equations and their componentwise defects still decide acceptance.
function log_direction(r,old,history,dt)
    h=TR.helium_direction(r,history[10],dt)
    raw=h.raw
    for g in eachindex(old)
        a,b,c=r.absorbed[g],r.emitted[g],r.lines[g]
        lhs=r.E[g]+max(a,0.)+max(-b,0.)+max(-c,0.)
        rhs=old[g]+max(-a,0.)+max(b,0.)+max(c,0.)
        v=lhs/rhs
        raw=setindex(raw,0<v<Inf ? log(v) : log(lhs)-log(rhs),11+g)
    end
    merge(h,(;raw))
end

function lw_exposure(pt,dt)
    g=pt.g_lw
    width=(pt.hi_ev[g]-pt.lo_ev[g])*EV_ERG/H_PLANCK
    dt*1.38e-12*C_LIGHT/(4π*1e-21*width)
end

function lw_defect(r,x,budget,tol)
    budget>0 || return r
    g=x.pt.g_lw
    g>0 && 10<=x.T<=1e4 && 10<=r.T<=1e4 || return r
    dose=lw_exposure(x.pt,x.interval[1])
    # The residual is energy per volume over the full interval. Count it
    # once against thermal storage and as an unshielded field error
    # persisting for the full step. Neither estimate bounds transport.
    cap=min(tol*x.d.nH_tot*K_BOLTZ*x.T,budget/dose)
    dose*max(x.E[g],r.E[g])<=budget || return r
    row=11+g
    cap>tol*r.scales[row] || return r
    scales=setindex(r.scales,cap/tol,row)
    merge(r,(;scales,defects=r.raw./scales))
end

function advance(x,cols,s,ot,::Val{G};tol=64eps(),budget=0.,retry=true) where G
    @assert G==length(x.E) && all(>(0),x.E)
    @assert 0<=budget<1 && 0<tol<1
    target=Cell.PressureWork(s.energy,s.totals[4]*s.rho,s.pressure,0.,true)
    a=merge(x,(d=TR.material(x.d,s.z),T=s.T,rho=s.rho))
    Cell.validate(a,cols,TR.ion_pair(s.z),tol)
    f=y->lw_defect(residual(a,cols,s.z,target,ot,y,Val(G)),a,budget,tol)
    y=SVector(Cell.densities(a.d)...,s.T,x.E...)
    retried=false
    r=try
        MI.invert(f,y,tol;polish=true,adjacent=true)
    catch err
        retry && err isa MI.NoConvergence || rethrow()
        retried=true
        g=v->log_direction(f(v),x.E,s.z,x.interval[1])
        solved=MI.invert(g,y,tol;polish=true,adjacent=true)
        checked=f(SVector(Cell.densities(solved.d)...,solved.T,solved.E...))
        MI.magnitude(checked)<=tol || throw(MI.NoConvergence(
            "retry verification",MI.magnitude(checked),argmax(abs.(checked.defects))))
        merge(solved,checked)
    end
    (;T,energy,pressure,E)=r
    state=(;s.rho,T,energy,pressure,z=TR.inventory(r.d,r.ions),s.totals)
    (;state,E,r,retried)
end
end
