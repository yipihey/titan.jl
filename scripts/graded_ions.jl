# Capture conservative H+ and D+ stage equations for offline verification.
include("graded_precision.jl")

function ion_stage(out,info,shells,st,old,cfg,bc,L,h,θ)
    empty!(inputs)
    snap = _line_snapshot(st,old,cfg,bc,L,h,θ,nothing)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    w.dmθ==snap[:dm] && w.xθ==snap[:h2_x] || error("Stale stage workspace")
    hp,dp = (tracer_terms(w,st,L,snap[:residual],shells,i) for i in (P.I_HP,P.I_DP))
    for k in shells
        a = inputs[(w.dθ[k],w.Tθ[k])]
        a.include_D && a.hp==w.xθ[P.I_HP,k] && a.xDp==w.xθ[P.I_DP,k] ||
            error("Mismatched ion inputs")
        d = P.species_densities(a.rho,a.X,a.Y,a.hp,a.h2,a.hep,a.hepp;
            xDp=a.xDp,xHD=a.xHD,include_D=true,d_over_h=a.d_over_h)
        d.nD_tot>1e-80 || error("Expected density-form kinetics")
        k50,k51,k52,k53 = P.hd_k50(a.T),P.hd_k51(a.T),P.hd_k52(a.T),P.hd_k53(a.T)
        cx = k50*d.nD*d.nHp - k51*d.nDp*d.nH
        fr = k52*d.nDp*d.nH2 - k53*d.nHD*d.nHp
        di = a.atom.ion*d.nD-a.atom.rec*d.nDp
        H = (a.atom.net-cx+fr)/d.nH_tot
        D = (cx-fr+di)/d.nD_tot
        H==w.dx_dt[P.I_HP,k] && D==w.dx_dt[P.I_DP,k] || error("Rate mismatch")
        row = (;st.nz,info.step,info.bins,info.bin,k,theta=θ,h,mass=w.dmn[k],eval_mass=w.dmθ[k],
            old_mass=old.dm[k],old_H=old.x_chem[P.I_HP,k],old_D=old.x_chem[P.I_DP,k],
            flux_H=hp[k].adv+hp[k].mix,flux_D=dp[k].adv+dp[k].mix,
            end_H=st.x_chem[P.I_HP,k],end_D=st.x_chem[P.I_DP,k],
            a.T,d.nH_tot,a.d_over_h,a.hp,a.xDp,a.h2,a.xHD,a.atom...,k50,k51,k52,k53,
            cx,fr,di,H,D,res_H=hp[k].residual,res_D=dp[k].residual)
        Experiment.append_row(joinpath(out,"ions.csv"),row)
    end
end

function replay_ions(lit,root,out,step,bins...)
    function observe(before,stage,st,cfg,bc,L,info,lines,res,ledger)
        shells = st.nz==101 ? (1:1) : st.nz==137 ? (1:2) : error("Unknown grid")
        old = build_old_stage(before,cfg)
        bdf = combine_bdf2_old(before,stage,cfg;bc,old_n=old)
        ion_stage(out,info,shells,stage,old,cfg,bc,L,GAMMA*info.dt_used,0.5)
        ion_stage(out,info,shells,st,bdf,cfg,bc,L,C2*info.dt_used,1.)
    end
    refine_cloud_step(replay_tables(lit,root),root,out,parse(Int,step),parse.(Int,collect(bins));observe)
end

abspath(PROGRAM_FILE)==(@__FILE__) && replay_ions(ARGS...)
