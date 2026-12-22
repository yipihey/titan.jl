# Offline only. Reuse the archived coupled atomic solve at each temperature.
include("graded_ledger.jl")
import Titan.Residuals as R
using Titan.FreeEnergyEOS: E0_H

function reference_composition(st,cfg,k)
    rho,T = st.rho[k],st.T[k]
    x = view(st.x_chem,:,k)
    inc = cfg.microphysics.include_deuterium
    Y_nuc = view(st.Y_nuc,:,k)
    metals = R._coupled_metal_comp(rho,cfg,Y_nuc)
    par = R.eos_parameters(cfg.microphysics)
    X,Y,doh,nn = R._chem_comp_from_nuc(Float64,rho,cfg,Y_nuc)
    d = R.species_densities(rho,X,Y,x[R.I_HP],x[R.I_H2],x[R.I_HEP],x[R.I_HEPP];
        include_D=inc,d_over_h=doh,xDp=inc ? x[R.I_DP] : 0.,xHD=inc ? x[R.I_HD] : 0.)
    (;rho,T,x,Y_nuc,metals,par,d,nn)
end

function reference_energies(st,cfg,cols,k)
    (;rho,T,x,Y_nuc,metals,par,d,nn) = reference_composition(st,cfg,k)
    H,He1,He2 = map(c->isnothing(c) ? nothing : c[k],cols)
    function energies(temp)
        p,u,_,a = R._eval_eos_cr(rho,temp,cfg;Y_nuc,x_chem=x,E_g=view(st.E,:,k),
            dr=st.r[k+1]-st.r[k],N_col_H=H,N_col_He1=He1,N_col_He2=He2)
        hi = isnothing(metals) ? Titan.FreeEnergyEOS.empty_heavy_ions(Float64) :
            R.metal_ions_fixed_hhe(rho,temp,d.nH2,d.nH,d.nHp,d.nHe,d.nHep,d.nHepp,d.ne,
                                   metals;par,mode=cfg.microphysics.metal_eos_mode)
        v,q = R.eos_nonlte_dens(rho,temp,d.nH2,d.nH,d.nHp,d.nHe,d.nHep,d.nHepp;
            nD=d.nD,nDp=d.nDp,nHD=d.nHD,n_n=nn,par,hi,
            cr_E_exc=a.H.E_exc+a.He1.E_exc+a.He2.E_exc,
            cr_P_ub=a.H.P_ub+a.He1.P_ub+a.He2.P_ub,neutral_reference=true)
        p==q || error("Pressure mismatch at shell $k")
        u,v
    end
    energies
end

function reference_probe(st,cfg,cols,k)
    (;rho,T,d) = reference_composition(st,cfg,k)
    energies = reference_energies(st,cfg,cols,k)
    dm = rho*Titan.MeshMotion.zone_volume(st.r[k],st.r[k+1],true)
    u,v = energies(T)
    offset = (big(d.nH_tot)+d.nD_tot)*E0_H/rho
    error_ulps = Float64((big(v)+offset-u)/eps(u))
    base = energy_spacing(st,cfg,cols,k)
    base.e==u || error("Baseline mismatch")
    shifted = probe_spacing(t->last(energies(t)),T,dm)
    (;k,T,u,v,error_ulps,spacing=dm*eps(u),shift_spacing=dm*eps(v),
      nd=base.nd,nu=base.nu,snd=shifted.nd,snu=shifted.nu,down=shifted.down,up=shifted.up)
end

function audit_reference(lit,root,inputs,out)
    replay_tables(lit,root)
    _,cfg,_ = Experiment.restore(root;exact_runtime=true)
    mkdir(out)
    for step in (488,530)
        folder = joinpath(inputs,string(step))
        rows = readlines(joinpath(folder,"ledger.csv"))
        for line in rows[2:end]
            row = Dict(zip(split(first(rows),','),split(line,',')))
            bins,bin = row["bins"],row["bin"]
            st,c = load_checkpoint(joinpath(folder,"$bins-$bin-end.h5"))
            c==cfg && st.nnuc==R.NNUC_NS ||
                error("Expected the same primordial gas")
            cols = state_lyman_cols(st,cfg)
            for k in 1:st.nz
                result = reference_probe(st,cfg,cols,k)
                Experiment.append_row(joinpath(out,"reference.csv"),(;step,bins,bin,result...))
            end
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && audit_reference(ARGS...)
