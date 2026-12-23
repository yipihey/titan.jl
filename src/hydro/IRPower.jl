# Smooth C∞ slab-attenuation mean `(1 - exp(-τ)) / τ` for `τ ≥ 0`, bounding single-pass
# pure-absorption optical depth across a half-zone to `τ * _atten_mean(τ) = 1 - exp(-τ) ≤ 1`.
@inline function _atten_mean(tau)
    tv = value(tau)
    tv <= 0.0 && return one(tau)
    if tv < 1.0e-4
        return one(tau) - tau * (0.5 - tau * ((1.0 / 6.0) - (1.0 / 24.0) * tau))
    end
    return -expm1(-tau) / tau
end

# Smooth C² ramp on `log(num / den)` over `[lo, hi]` (`0 < exp(lo) < exp(hi)`), evaluated without
# forming `num / den` or `log` outside `(exp(lo), exp(hi))` so `num <= 0` or `den <= 0` (e.g. cold
# Wien-tail `emiss == 0` or `E == 1e-250`) has exact value and zero ForwardDiff partials everywhere.
@inline function _log_ratio_ramp(num, den, lo::Float64, hi::Float64)
    nv = value(num)
    dv = value(den)
    z  = zero(num + den)
    nv <= 0.0 && return z
    if dv > 0.0
        nv <= exp(lo) * dv && return z
        nv >= exp(hi) * dv && return one(z)
        return smooth_ramp(log(num / den), lo, hi)
    end
    return one(z)
end

# Effective interface opacity across face `j` between zones `j-1` and `j`:
# preserves `interface_chi` (`SLABFLUX`) identically in LTE diffusive interiors, optically thin
# cavities, pure-scattering jumps, and outgoing photospheres (`χ_up ≥ χ_dn`), while attenuating an
# unresolved downstream non-LTE excess pure-absorption jump (`Δκ_a = κ_{a,dn} - κ_{a,up} > 0`,
# `Δτ_a = M_dn Δκ_a > 0.10`) over its exponential absorption skin `1 - exp(-Δτ_a) ≤ 1` with zero
# dependence of the gate weight on `κ_{a,dn}` so `∂avchi/∂χ_dn > 0` holds strictly everywhere.
# Covers both free-streaming cavities (`|h| > 0.10`, `τ_up < 1`) and translucent/scattering-thick
# ionized Strömgren cavities (`τ_{a,up} < 600`, `E_up > E_dn`, such as He III → He II inside an H II
# envelope where `f ≈ 1/3`, `|h| ≪ 0.10`, and `SLABFLUX` `√(χ_up χ_dn)` would otherwise create a
# discrete S-curve hysteresis fold).
@inline function _absorbing_front_chi(chi_m, chi_p, sig_m, sig_p, dm_m, dm_p, A_j, h, slab_flux::Bool)
    chi_slab = interface_chi(chi_m, chi_p, dm_m, dm_p, A_j, slab_flux)
    hv = value(h)
    abs(hv) <= 0.10 && return chi_slab
    ln_ratio = log(chi_p / chi_m)
    tau_m = chi_m * dm_m / A_j
    tau_p = chi_p * dm_p / A_j
    M_m = 0.5 * dm_m / A_j
    M_p = 0.5 * dm_p / A_j
    kap_a_p = value(chi_p) > value(sig_p) ? (chi_p - sig_p) : zero(chi_p)
    kap_a_m = value(chi_m) > value(sig_m) ? (chi_m - sig_m) : zero(chi_m)
    tau_a_p = kap_a_p * M_p
    tau_a_m = kap_a_m * M_m
    s_out = smooth_ramp(h,  0.10, 0.40) * smooth_ramp(ln_ratio,  0.0, 1.0) *
            flux_tie_weight(tau_m, 0.10, 1.0) * smooth_ramp(tau_a_p, 0.50, 2.00)
    s_in  = smooth_ramp(-h, 0.10, 0.40) * smooth_ramp(-ln_ratio, 0.0, 1.0) *
            flux_tie_weight(tau_p, 0.10, 1.0) * smooth_ramp(tau_a_m, 0.50, 2.00)
    w_tot = s_out + s_in
    value(w_tot) <= 0.0 && return chi_slab
    m_tot = dm_m + dm_p
    if value(s_out) > 0.0
        chi_p_e = sig_p + kap_a_p * _atten_mean(tau_a_p)
        chi_att = (dm_m * chi_m + dm_p * chi_p_e) / m_tot
        return chi_slab * exp(s_out * log(chi_att / chi_slab))
    else
        chi_m_e = sig_m + kap_a_m * _atten_mean(tau_a_m)
        chi_att = (dm_m * chi_m_e + dm_p * chi_p) / m_tot
        return chi_slab * exp(s_in * log(chi_att / chi_slab))
    end
end

@inline function _absorbing_front_chi(chi_m, chi_p, sig_m, sig_p, dm_m, dm_p, A_j, h, slab_flux::Bool,
                                      E_m, E_p, emiss_m, emiss_p, kap_E_m, kap_E_p)
    chi_slab = interface_chi(chi_m, chi_p, dm_m, dm_p, A_j, slab_flux)
    M_m = 0.5 * dm_m / A_j
    M_p = 0.5 * dm_p / A_j
    kap_a_p = value(chi_p) > value(sig_p) ? (chi_p - sig_p) : zero(chi_p)
    kap_a_m = value(chi_m) > value(sig_m) ? (chi_m - sig_m) : zero(chi_m)
    dkap_out = kap_a_p - kap_a_m

    if value(dkap_out) > 0.0
        dtau_out = dkap_out * M_p
        if value(dtau_out) > 0.10
            tau_m   = chi_m * dm_m / A_j
            tau_a_m = kap_a_m * M_m
            s_str   = smooth_ramp(h, 0.10, 0.40) * flux_tie_weight(tau_m, 0.10, 1.0)
            s_diff  = flux_tie_weight(tau_a_m, 150.0, 600.0) * _log_ratio_ramp(E_m, E_p, 0.20, 1.00)
            w_gate  = s_str + s_diff - s_str * s_diff
            if value(w_gate) > 0.0
                r_ramp    = smooth_ramp(dtau_out, 0.10, 1.10)
                r_att     = w_gate * r_ramp
                chi_p_cap = sig_p + kap_a_m - expm1(-dtau_out) / M_p
                chi_p_e   = value(r_att) >= 1.0 ? chi_p_cap : ((one(r_att) - r_att) * chi_p + r_att * chi_p_cap)
                r_str     = s_str * r_ramp
                chi_ser   = (dm_m * chi_m + dm_p * chi_p_e) / (dm_m + dm_p)
                value(r_str) >= 1.0 && return chi_ser
                chi_g     = interface_chi(chi_m, chi_p_e, dm_m, dm_p, A_j, slab_flux)
                value(r_str) <= 0.0 && return chi_g
                return chi_g * exp(r_str * log(chi_ser / chi_g))
            end
        end
    elseif value(dkap_out) < 0.0
        dkap_in = -dkap_out
        dtau_in = dkap_in * M_m
        if value(dtau_in) > 0.10
            tau_p   = chi_p * dm_p / A_j
            tau_a_p = kap_a_p * M_p
            s_str   = smooth_ramp(-h, 0.10, 0.40) * flux_tie_weight(tau_p, 0.10, 1.0)
            s_diff  = flux_tie_weight(tau_a_p, 150.0, 600.0) * _log_ratio_ramp(E_p, E_m, 0.20, 1.00)
            w_gate  = s_str + s_diff - s_str * s_diff
            if value(w_gate) > 0.0
                r_ramp    = smooth_ramp(dtau_in, 0.10, 1.10)
                r_att     = w_gate * r_ramp
                chi_m_cap = sig_m + kap_a_p - expm1(-dtau_in) / M_m
                chi_m_e   = value(r_att) >= 1.0 ? chi_m_cap : ((one(r_att) - r_att) * chi_m + r_att * chi_m_cap)
                r_str     = s_str * r_ramp
                chi_ser   = (dm_m * chi_m_e + dm_p * chi_p) / (dm_m + dm_p)
                value(r_str) >= 1.0 && return chi_ser
                chi_g     = interface_chi(chi_m_e, chi_p, dm_m, dm_p, A_j, slab_flux)
                value(r_str) <= 0.0 && return chi_g
                return chi_g * exp(r_str * log(chi_ser / chi_g))
            end
        end
    end
    return chi_slab
end

# At an internal face the thin constraint already uses ray power.
# Transfer the complementary fraction of the moment discrepancy to
# the outgoing hemisphere. Keep the inward solution and ray turning
# conditions unchanged. When radiation streams directionally (`|h| > 0.10`),
# weight by the upstream cell's optical depth so an optically thin upstream
# cavity streams freely into an optically thick absorber without upstream damming,
# while an opaque upstream photosphere (`τ_up ≫ 1`) remains diffusive (`wt = 0`).
@inline function _face_tie(w,g,j,radiation)
    dm = w.dθ[j-1]*w.chi_m[g,j-1]*(w.rθ[j]-w.rθ[j-1])
    dp = w.dθ[j]*w.chi_m[g,j]*(w.rθ[j+1]-w.rθ[j])
    wt_pair = flux_tie_weight(0.5*(dm+dp),radiation.flux_tie_lo,radiation.flux_tie_hi)
    if (g == 1 && radiation.transient_ir) || !hasproperty(w, :h_edd)
        return wt_pair
    end
    h = w.h_edd[g,j]
    abs(value(h)) <= 0.10 && return wt_pair
    s_out = smooth_ramp(h,  0.10, 0.40)
    s_in  = smooth_ramp(-h, 0.10, 0.40)
    wt_m  = flux_tie_weight(dm, radiation.flux_tie_lo, radiation.flux_tie_hi)
    wt_p  = flux_tie_weight(dp, radiation.flux_tie_lo, radiation.flux_tie_hi)
    return (one(wt_pair) - s_out - s_in) * wt_pair + s_out * wt_m + s_in * wt_p
end

# Both the conservative energy row and the angular iteration must use
# the same pressure work, including the comoving boundary correction.
@inline function _face_work(w,j,fl,fr,left,right,Ew,wt)
    thin = _thin_work_pressure(fl,fr,w.rcθ[j-1],w.rθ[j],w.rcθ[j],Ew)
    pressure = _work_pressure(left,right,w.dmθ[j-1],w.dmθ[j],thin,wt)
    w.Aθ[j]*w.uθ[j]*pressure
end

function _ir_face_power(w,j,fr,wt,edge)
    r = w.rθ
    E = view(w.Eθ,1,:)
    fl = w.f_edd[1,j-1]
    qs = vefq(fl,fr,r[j-1],r[j],r[j+1],true)
    # The mesh is fixed, so advection and pressure work use one donor.
    Ew = _radiation_face_energy(E,r,w.rcθ,w.uθ[j],j,length(E))
    work = _face_work(w,j,fl,fr,fl*E[j-1]/qs,qs*fr*E[j],Ew,wt)
    adv = w.Aθ[j]*w.ur[j]*Ew
    (w.Aθ[j]*(w.Fθ[1,j]+w.uθ[j]*edge)+adv+work)/C_LIGHT
end

function _match_ir!(w,geo,out,exits,bath,h,chi,edge,cfg)
    S = eltype(out.energy)
    n = length(chi)
    g = geo.disk
    f = view(w.f_edd,1,:)
    change = zeros(S,length(g.area))
    increments = zeros(S,n)
    gains = ones(S,n)
    # Each incident perturbation has a homogeneous response along the
    # segment. Cache the attenuation and segment average for this shell.
    trans = similar(change)
    mean = similar(change)
    valid = true
    propagating = false
    # Only the frozen band preconditioner has dual w with real rays.
    project(x) = S === Float64 ? value(x) : x
    for k in 2:n
        wt = _face_tie(w,1,k,cfg.radiation)
        weight = project(1-wt)
        # A transparent core needs no matching or propagated corrections.
        propagating |= !iszero(value(weight))
        propagating || continue
        # The previous shell changed the incident field by change[i].
        # Its contribution and the response to a unit fractional gain
        # are both needed for the right-hand pressure factor.
        hemisphere = dJ = dK = oldJ = oldK = zero(S)
        # Only rays that turned in an earlier shell cross face k.
        crossing = 1:(k-1)*g.rings
        for i in crossing
            idx = g.offset[i]+k
            depth = (chi[k]+inv(h))*g.length[idx]
            trans[i] = exp(-depth)
            mean[i] = -expm1(-depth)/depth
            I = bath+exits[idx-1]+change[i]
            valid &= value(I) >= 0
            hemisphere += g.area[i]*I
            wJ = g.area[i]*g.length[idx]*mean[i]
            wK = geo.weight[k,i]*mean[i]
            oldJ += wJ*change[i]
            oldK += wK*change[i]
            dJ += wJ*I
            dK += wK*I
        end
        V = g.volume[k]
        dJ /= V
        dK /= V
        J = bath+out.energy[k]
        K = J*f[k]+oldK/V
        J += oldJ/V
        delta = zero(S)
        if !iszero(value(weight))
            if value(hemisphere) > 0
                # Only pressure work feeds back through K/J, at order
                # u/c. Eight sweeps reduce a 1% contraction to roundoff.
                # Test the actual defect below, independent of that estimate.
                for _ in 1:8
                    fr = (K+delta*dK)/(J+delta*dJ)
                    lab = project(_ir_face_power(w,k,fr,wt,edge))
                    delta = weight*(lab-out.power_c[k])/hemisphere
                end
            else
                valid = false
            end
        end
        increments[k] = delta*hemisphere
        gains[k] += delta
        valid &= value(gains[k]) >= 0
        for i in crossing
            idx = g.offset[i]+k
            change[i] += delta*(bath+exits[idx-1]+change[i])
            added = mean[i]*change[i]
            out.outward[idx],out.out_lo[idx] =
                TimeRays._store(out.outward[idx],out.out_lo[idx]+added)
            shell = g.area[i]*g.length[idx]*added/V
            out.energy[k] += shell
            out.change[k] += shell
            change[i] *= trans[i]
            out.power_c[k+1] += g.area[i]*change[i]
        end
        pressure = TimeRays.pressure_integral(g,out,geo.weight,k)/V
        f[k] = (bath/3+pressure)/(bath+out.energy[k])
        if !iszero(value(weight))
            # Measure the fractional gain error in the outgoing hemisphere.
            lab = project(_ir_face_power(w,k,f[k],wt,edge))
            defect = increments[k]-weight*(lab-out.power_c[k])
            valid &= abs(value(defect)) <= cfg.solver.newton_tol*value(hemisphere)
        end
    end
    (;increments,gains,valid)
end
