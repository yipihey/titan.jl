using Titan.EnergyLedger: _Wide

# Preserve the derivatives of the physical rate. Only the primal
# arithmetic changes, as for the continuum exchange in ResidualAssembly.
replace_power(x::Float64,y) = Float64(y)
replace_power(x,y) = (x-Titan.ModelAtom.pval(x))+Float64(y)

function install_products()
    bb = "dL = ln.ΔE * bA * (n_lev[ln.u] * (one(S) + nbar) - n_lev[ln.l] * ln.g_ratio * w_ul * nbar)"
    two = "dL = tp.ΔE * tp.A2 * (n_lev[tp.u] - n_lev[tp.l] * rev)"
    single = """
    if g<=2 && line_slope !== nothing
        o = Main._Wide(pval(E_g[g]))*pval(inv_norm_g[g])*pval(boltz)/pval(om)
        upper = pval(n_lev[ln.u])*(1.0+o)
        lower = Main._Wide(pval(n_lev[ln.l]))*ln.g_ratio*pval(w_ul)*o
        dL = Main.replace_power(dL,(upper-lower)*(ln.ΔE*pval(bA)))
    end
    """
    double = """
    if g<=2 && line_slope !== nothing && pval(rg)>0.0
        ra = Main._Wide(pval(E_g[g]))*pval(inv_norm_g[g])
        lower = Main._Wide(pval(n_lev[tp.l]))*tp.g_ratio*pval(_exp_neg_safe(ncs*α3*tp.dv_ub))*ra*ra*pval(boltz)
        dL = Main.replace_power(dL,(Main._Wide(pval(n_lev[tp.u]))-lower)*(tp.ΔE*tp.A2))
    end
    """
    change_method(Titan.ModelAtom,"src/kinetics/AtomSolve.jl",
        ("f423fb500cd8c88b27053d468cef01ac136bdc6ebd817d7245fcb0e66ed42b04",),
        "function _solve_atom_qss_impl(",[bb=>bb*"\n"*single,two=>two*"\n"*double])
end

# Atomic rate caches use the leading energy. Apply the stored direct
# derivative to the remainder after every cache lookup. For a single
# photon this is linear at fixed populations. The quadratic reverse
# term omits the square of a sub-spacing change in this trial.
function tail_edit()
    marker = "line_loss = if old.lines !== nothing"
    insert = """
    @assert reuse_cr && cfg.solver.correct_thermal_groups && cfg.radiation.compensated_exchange
    @assert θ==1 || θ==0.5
    for k in 1:nz, g in 1:2
        energy = Main._Wide(value(En[g,k]),rws.E_lo[g,k])
        if θ==0.5
            energy = (energy+Main._Wide(old.E[g,k],old.ir.energy_lo[g,k]))*0.5
        end
        tail = Float64(energy-value(Eθ[g,k]))
        Λ_line[g,k] += rws.cr_trips[k].line_slope[g]*tail
    end
    """
    marker=>insert*marker
end
