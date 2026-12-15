# Read only the converged residual workspace in the pinned cloud replay.
# Preserve the old conserved moment even when its BDF extrapolation is negative.
using Titan.Residuals: _resid_ws, idx_E, idx_F
using Titan.Constants: C_LIGHT
using Titan.MultigroupRad: flux_tie_weight

function record_lw(st,sink,L,cfg,dt,theta,old)
    g = searchsortedfirst(cfg.radiation.edges_ev,12.4)
    g==3 && cfg.mesh.mode===:eulerian || error("Expected the fixed cloud grid and LW group 3")
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    w.En==st.E && w.Fn==st.F && w.dmθ==sink[:dm] && w.emiss==sink[:emiss] ||
        error("Stale stage workspace")
    rows = sink[:residual]
    optical(k) = w.dθ[k]*w.chi_m[g,k]*(w.rθ[k+1]-w.rθ[k])
    for k in 1:st.nz
        j = k+1
        # Mechanical transport (advection, work and incident bin-edge
        # terms) is recovered independently as the remainder in the audit.
        energy = rows[(k-1)*L.neqn+idx_E(L,g)]
        momentum = rows[(j-1)*L.neqn+idx_F(L,g)]
        tau = j<=st.nz ? (optical(k)+optical(j))/2 : NaN
        tie = j<=st.nz ? flux_tie_weight(tau,cfg.radiation.flux_tie_lo,cfg.radiation.flux_tie_hi) : NaN
        # The final face uses its boundary equation, not an interior tie.
        Experiment.append_row(joinpath(dirname(tracefile[]),"lw.csv"),
            (;step=st.step+1,solve=solve_number[],dt,theta,k,volume=w.dVn[k],mass=w.dmθ[k],
              cs=sink[:cs][k],old_erg=old.E_vol[g,k],E=st.E[g,k],stage_E=w.Eθ[g,k],
              opacity=w.kap_E[g,k],emissivity=w.emiss[g,k],line_source=w.Λ_line[g,k],
              inner=w.Aθ[k]*w.Fθ[g,k],outer=w.Aθ[j]*w.Fθ[g,j],area=w.Aθ[j],
              stage_F=w.Fθ[g,j],flux=st.F[g,j],tau,tie,h=w.h_edd[g,j],energy,momentum))
    end
    nothing
end
