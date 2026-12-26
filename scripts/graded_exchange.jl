# Isolate the neutral reaction cycle at fixed checkpoint composition.
include("graded_reference.jl")
import Titan.PrimordialNet as P

function neutral_inputs(st,cfg,k)
    (;rho,T,d,metals,par) = reference_composition(st,cfg,k)
    ne = isnothing(metals) ? d.ne : d.ne+R.metal_ions_fixed_hhe(rho,T,d.nH2,d.nH,d.nHp,
        d.nHe,d.nHep,d.nHepp,d.ne,metals;par,mode=cfg.microphysics.metal_eos_mode).ne_I
    eq = P.equilibrium_constants(T,d.nH2,d.nH,d.nHp,d.nHe,d.nHep,d.nHepp,ne;par)
    # No photon inputs needed for the dissociation constants or neutral rates.
    ions = P._molecular_intermediates(T,d,d.nH,ne,eq,Float64[],Float64[],nothing,true,Float64)
    h = P._neutral_h2(T,d,d.nH,ne,eq,Float64[],nothing,0.,ions.Btot,Float64)
    (;rho,T,d,ne,eq,ions,h)
end

function neutral_cycle(st,cfg,k)
    (;rho,T,d,ne,eq,ions,h) = neutral_inputs(st,cfg,k)
    df = P._scx(-eq.lnK_H,d.nDp,ne)
    dm = P._smooth_min4(d.nD,1e6*df+1e3*d.nD_tot*h.mol_t_gate)
    hd3 = h.R_3b_neu*(h.nH_mol*dm-P._xexp(ions.lnK_HD,d.nHD))
    fr,nx = P._hd_exchange(T,d.nD,d.nDp,d.nHD,d.nH,d.nHp,d.nH2)
    # All three ratios use Q = nHD*nH/(nD*nH2).
    q = (d.nHD/d.nD)*(d.nH/d.nH2)
    q3 = exp(eq.lnK_H2-ions.lnK_HD)
    guard = (dm/d.nD)*(d.nH/h.nH_mol)
    qex = P.hd_k54(T)/P.hd_k55(T)
    v = Titan.MeshMotion.zone_volume(st.r[k],st.r[k+1],true)
    (;k,T,rho,v,q,q3,guard,qex,h2_3b=h.R_H2_3b_neu,hd3,nx,fr)
end

function audit_exchange(lit,root,out,steps...)
    replay_tables(lit,root)
    _,cfg,_ = Experiment.restore(root;exact_runtime=true)
    cfg.microphysics.include_deuterium || error("Need deuterium")
    mkdir(out)
    for arg in steps
        step = parse(Int,arg)
        st,c = load_checkpoint(joinpath(root,"ck",@sprintf("ck_%09d.h5",step)))
        c==cfg && st.nnuc==R.NNUC_NS || error("Unexpected configuration")
        for k in 1:st.nz
            result = neutral_cycle(st,cfg,k)
            Experiment.append_row(joinpath(out,"zones.csv"),(;step,result...))
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && audit_exchange(ARGS...)
