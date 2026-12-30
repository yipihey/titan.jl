# At an internal face the thin constraint already uses ray power.
# Transfer the residual discrepancy of the solved lab flux to
# the outgoing hemisphere. Keep the inward solution and ray turning
# conditions unchanged. No new optical depth scale enters this split.
@inline function _face_tie(w,g,j,radiation)
    depth(k) = w.dθ[k]*w.chi_m[g,k]*(w.rθ[k+1]-w.rθ[k])
    flux_tie_weight((depth(j-1)+depth(j))/2,radiation.flux_tie_lo,radiation.flux_tie_hi)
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
        # The momentum row already blends moment and ray transport.
        # Scaling its remaining flux mismatch a second time leaves a
        # duration-dependent angular storage term in the receiving cell.
        # At a fully tied face the residual enforces equal powers. Avoid
        # feeding off-solution Newton flux errors back into transparent rays.
        weight = isone(value(wt)) ? zero(S) : one(S)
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
