# Test a stricter residual criterion for weak LW updates in an isolated replay.
include("native_cloud_lw.jl")
using Titan.Constants: C_LIGHT, EV_ERG, H_PLANCK
const decisions = NamedTuple[]

function weak_update(st,old,nk,cfg,bc,L,dt,theta,it,sc)
    update = last(corrections)
    tol = cfg.solver.newton_tol
    @assert (update.it,update.dt,update.theta)==(it,dt,theta)
    update.nonlw<=tol<update.lw<=sqrt(tol) || return false
    limit = min(tol,cfg.solver.h2_coupling_tol)
    # Apply to the recorded cold, externally dark cloud only. No
    # temperature extrapolation or combined gas+radiation energy rows.
    @assert bc.rad_inner==:reflect && bc.rad_outer==:cmb && cfg.radiation.t_cmb==54.5
    @assert cfg.mesh.mode==:eulerian && theta in (0.5,1.0)
    any(sc.rad_therm) && return false
    interval = dt/(theta==0.5 ? Titan.Trbdf2.GAMMA : Titan.Trbdf2.C2)
    low,high=cfg.radiation.edges_ev[2:3]
    factor=1.38e-12*C_LIGHT/(4π*1e-21*((high-low)*EV_ERG/H_PLANCK))
    n = st.nz
    w = Titan.Residuals._resid_ws(Float64,n,L.ng,L.ns,st.nnuc)
    exposure = heat = impulse = defect = 0.
    for k in 1:n
        10<=w.Tθ[k]<=1e4 && 10<=st.T[k]<=1e4 || return false
        # Bound forward destruction without credit for shielding.
        exposure=max(exposure,interval*factor*max(abs(old.E[3,k]),st.E[3,k],abs(w.Eθ[3,k])))
        sound=w.csθ[k]
        acoustic=w.dmθ[k]*sound^2
        # Sum magnitudes, so emission cannot cancel absorption or the
        # line source. Include the defect of the unscaled energy balance.
        exchange=(C_LIGHT*abs(w.kap_E[3,k]*w.Eθ[3,k])+abs(w.emiss[3,k]))*w.dmθ[k] +
                 abs(w.Λ_line[3,k])*w.dVθ[k]
        heat=max(heat,interval*exchange/acoustic)
        row=(k-1)*L.neqn+Titan.Residuals.idx_E(L,3)
        defect=max(defect,interval*abs(nk.R_try[row])/acoustic)
        if k>1
            force=abs(w.chi_mom[3,k]*w.Fθ[3,k])/C_LIGHT
            impulse=max(impulse,interval*force/min(w.csθ[k-1],sound))
        end
    end
    ok=max(exposure,heat,impulse,defect)<=limit
    push!(decisions,(;correction=length(corrections),interval,exposure,heat,impulse,defect,limit,ok))
    ok
end

function trial(body)
    marker="if step_conv || qs_conv || res_conv"
    @assert count(marker,body)==1
    # Broaden only the existing quasi-static path. Retain its full
    # residual cap (tol/4), merit check, convection test and rescue veto.
    hook="""
    if !step_conv && !qs_conv && !is_rescue_step && it>=2 && merit1_acc<=2tol
        qs_conv = Main.weak_update(st,old,nk,cfg,bc,L,dt,θ,it,sc_it)
    end
    """
    replace(body,marker=>hook*marker)
end

if abspath(PROGRAM_FILE)==@__FILE__
    @assert ARGS[4]=="step"
    install_observer(ARGS[1];transform=trial)
    Base.invokelatest(replay,ARGS...)
    for row in decisions
        Experiment.append_row(joinpath(ARGS[3],"decisions.csv"),row)
    end
end
