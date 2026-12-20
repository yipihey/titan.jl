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

# Effective interface opacity across face `j` between zones `j-1` and `j`:
# preserves `interface_chi` (`SLABFLUX`) identically in diffusive interiors (`|h| ≤ 0.10` or
# optically thick upstream `τ_up ≥ 1`), optically thin cavities, pure-scattering jumps, and
# outgoing photospheres (`χ_up ≥ χ_dn`), while attenuating an unresolved downstream cold
# absorption wall (`χ_dn > χ_up`, `|h| > 0.10`, optically thin upstream `τ_up < 1`) over its
# exponential absorption skin `1 - exp(-τ_{a,dn}) ≤ 1` so free-streaming ionizing photons
# deposit single-scattering momentum `≤ L_g / c` without damming upstream radiation energy.
@inline function _absorbing_front_chi(chi_m, chi_p, sig_m, sig_p, dm_m, dm_p, A_j, h, slab_flux::Bool)
    chi_slab = interface_chi(chi_m, chi_p, dm_m, dm_p, A_j, slab_flux)
    hv = value(h)
    abs(hv) <= 0.10 && return chi_slab
    ln_ratio = log(chi_p / chi_m)
    tau_m = chi_m * dm_m / A_j
    tau_p = chi_p * dm_p / A_j
    s_out = smooth_ramp(h,  0.10, 0.40) * smooth_ramp(ln_ratio,  0.0, 1.0) * flux_tie_weight(tau_m, 0.10, 1.0)
    s_in  = smooth_ramp(-h, 0.10, 0.40) * smooth_ramp(-ln_ratio, 0.0, 1.0) * flux_tie_weight(tau_p, 0.10, 1.0)
    w_tot = s_out + s_in
    value(w_tot) <= 0.0 && return chi_slab
    m_tot = dm_m + dm_p
    if value(s_out) > 0.0
        M_p     = 0.5 * dm_p / A_j
        kap_a_p = value(chi_p) > value(sig_p) ? (chi_p - sig_p) : zero(chi_p)
        chi_p_e = sig_p + kap_a_p * _atten_mean(kap_a_p * M_p)
        chi_att = (dm_m * chi_m + dm_p * chi_p_e) / m_tot
        u       = log(chi_att / chi_slab)
        u_neg   = 0.5 * (u - sqrt(u * u + 1.0e-6))
        return chi_slab * exp(s_out * u_neg)
    else
        M_m     = 0.5 * dm_m / A_j
        kap_a_m = value(chi_m) > value(sig_m) ? (chi_m - sig_m) : zero(chi_m)
        chi_m_e = sig_m + kap_a_m * _atten_mean(kap_a_m * M_m)
        chi_att = (dm_m * chi_m_e + dm_p * chi_p) / m_tot
        u       = log(chi_att / chi_slab)
        u_neg   = 0.5 * (u - sqrt(u * u + 1.0e-6))
        return chi_slab * exp(s_in * u_neg)
    end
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
