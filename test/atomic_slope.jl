# A process-local approximate diagonal for the thermal correction only.
# Keep the original residual, Jacobian products and all acceptance checks.
include("atomic_replay.jl")
using Titan.Constants: EV_ERG, K_BOLTZ, A_RAD, C_LIGHT

function frozen_lines!(dest,x,r,E;order=(1,2,3))
    kt=K_BOLTZ*x.T
    invroot=inv(sqrt(x.T))
    atom=r.models[1]
    lo=atom.lo_ev.*EV_ERG
    scale=[inv(A_RAD*x.T^4*Atoms.planck_frac_scaled(lo[g]/kt,atom.hi_ev[g]*EV_ERG/kt))
           for g in eachindex(E)]
    for i in order
        sol=(r.H,r.He1,r.He2)[i]
        atom=r.models[i]
        col=(x.N_col_H,x.N_col_He1,x.N_col_He2)[i]
        v=x.nc*(i==1 ? x.α3_H : x.α3_He)
        n=sol.n_lev
        for l in atom.lines
            g=l.g_line
            b=l.is_res && col>0 ? Atoms._voigt_beta(col*(l.sigma0_T1*invroot),l.av_T1*invroot) : 1.
            b>0 || continue
            y=l.ΔE/kt
            om=y>35 ? 1. : -expm1(-y)
            weight=Atoms._exp_neg_safe(v*l.dv_ub)
            docc=scale[g]*Atoms._exp_neg_safe((l.ΔE-lo[g])/kt)/om
            dest[g]+=l.ΔE*(b*l.Aul)*(n[l.u]-n[l.l]*l.g_ratio*weight)*docc
        end
        for l in atom.twoph
            g=l.g_mid
            rev=l.g_ratio*Atoms._exp_neg_safe(v*l.dv_ub)*Atoms._exp_neg_safe((l.ΔE-2*lo[g])/kt)
            dest[g]-=l.ΔE*l.A2*n[l.l]*rev*(2*(E[g]*scale[g]))*scale[g]
        end
    end
    @assert all(isfinite,dest)
    dest
end

function atomic_diagonal(st,cfg,L,dt,theta,sink)
    w=Titan.Residuals._resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    @assert w.En==st.E && w.E_lo==st.E_lo && w.kap_E==sink[:kap_E] && w.dmθ==sink[:dm]
    slope=zeros(size(st.E))
    for k in findall(sink[:rad_therm])
        x,E=atomic_inputs(w,st,cfg,sink,k,theta)
        r=atom_solution(x,E,cfg.radiation.edges_ev)
        # IR also includes molecular exchange. Check all pure atomic groups.
        for g in 2:L.ng
            @assert r.H.Λ_bb_g[g]+r.He1.Λ_bb_g[g]+r.He2.Λ_bb_g[g]==w.Λ_line[g,k]
        end
        frozen_lines!(view(slope,:,k),x,r,E)
        slope[:,k].*=(-theta*w.dVθ[k])
    end
    slope
end

function install_atomic_diagonal(path)
    install_reader()
    src=read(path,String)
    for (key,value) in (
        "include_ir=!isempty(trial.E_lo)"=>"include_ir=!isempty(trial.E_lo),atomic=nothing",
        "isfinite(slope) &&"=>"atomic===nothing || (slope+=atomic[g,k])\n            isfinite(slope) &&",
        "room;include_ir)"=>"room;include_ir,atomic=before[:atomic])",
        "trial = copy(st)"=>"before[:atomic]=Main.atomic_diagonal(st,cfg,L,dt,θ,before)\n    trial = copy(st)")
        @assert count(key,src)==1
        src=replace(src,key=>value)
    end
    Base.include_string(Titan.Trbdf2,src,path)
end
