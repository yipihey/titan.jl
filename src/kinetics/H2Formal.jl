# A single frequency interval in velocity units works for every transition.
# α and η below are integrated over velocity, not over frequency.
function _coefficients(model,T,T_cmb)
    nt,n = length(model.transitions),length(T)
    B = [_planck_Bnu(tr.ν,t) for tr in model.transitions, t in T]
    bg = [_planck_Bnu(tr.ν,T_cmb) for tr in model.transitions]
    (;B,bg,α=zeros(nt,n),η=zeros(nt,n))
end

function _update_lines!(coeff,model,pops,nH2)
    @inbounds for k in eachindex(nH2)
        scale = H_PLANCK*C_LIGHT/(4π)*nH2[k]
        for (i,tr) in enumerate(model.transitions)
            coeff.α[i,k] = scale*(pops[tr.l,k]*tr.Blu - pops[tr.u,k]*tr.Bul)
            coeff.η[i,k] = scale*pops[tr.u,k]*tr.Aul
        end
    end
end

# Excess over the continuum-only solution, propagated separately so that a
# faint line in a bright field need not be recovered by subtracting spectra.
# e, q and w correspond to total depth t = a + c. For positive line opacity
# factor q(t)-q(c) = a/t * (exp(-c)*q(a)-q(c)) to avoid losing weak lines.
@inline function _excess(D,Ic,B,a,j,c,e,q,w,ec,qc,wc)
    if c == 0
        return e*D + q*(j-a*Ic), 0.0
    elseif a == 0
        return e*D + q*j, q*D + w*j
    elseif a > 0
        _,_,wa = _weights(a)
        de = ec*expm1(-a)
        # q(c)-exp(-c) = c*(q(c)-w(c)); avoid cancellation at either end.
        difference = c < 1 ? c*(qc-wc) : qc-ec
        dq = -a/(a+c)*(difference+ec*a*wa)
    else
        # True gain. No source-function division or extinction clipping.
        de = -e*expm1(a)
        dq = q-qc
    end
    return e*D + de*(Ic-B) + q*(j-a*B), q*D + dq*(Ic-B) + w*(j-a*B)
end

# One leg of a projected annulus. At a given transition the incident
# continuum and the line-free solution are flat across its narrow band.
function _leg!(ws,ray,grid,coeff,χc,volume,model,profile,I,D,Ic,leg,diagnostics)
    n = ws.nz
    inward = leg == -1
    @inbounds for k in (inward ? (n:-1:ray.first) : (ray.first:n))
        ds = ray.path[k]
        fraction = ray.area*ds/volume[k]
        c = χc[k]*ds
        ec,qc,wc = _weights(c)
        # One profile for all transitions, including their Doppler shifts.
        for b in eachindex(grid.v)
            x = (grid.v[b]-leg*ray.shift[k])/grid.widths[k]
            profile[b] = abs(x) < 6 ? exp(-x*x)/(sqrt(π)*grid.widths[k]) : 0.0
        end
        for (i,tr) in enumerate(model.transitions)
            α,η = coeff.α[i,k],coeff.η[i,k]
            B = coeff.B[i,k]
            base = Ic[i]
            J = L = beta = Je = absorption = power = 0.0
            for b in eachindex(grid.v)
                ϕ = profile[b]
                Δv = grid.weights[b]
                # Outside this shell's profile only the continuum acts.
                # Attenuate incoming excess from other shells even here.
                if ϕ == 0
                    if c != 0
                        I[b,i] = I[b,i]*ec + (c*B)*qc
                        if diagnostics
                            absorption += Δv*(qc*D[b,i])
                            D[b,i] *= ec
                        end
                    end
                    diagnostics && (power += Δv*D[b,i])
                    continue
                end
                a = α*(ϕ*ds)
                j = η*(ϕ*ds)
                e,q,w = _weights(a+c)
                incident = I[b,i]
                I[b,i] = incident*e + (j+c*B)*q
                external = incident*q + c*w*B
                avg = external + j*w
                wt = Δv*ϕ
                J += wt*avg
                if a > 0
                    L += wt*(a*w)
                    beta += wt*(q+c*w)
                    Je += wt*external
                else
                    # No positive local opacity to split off. Use ordinary
                    # Lambda iteration for this part of the profile.
                    beta += wt
                    Je += wt*avg
                end
                if diagnostics
                    Dout,Davg = _excess(D[b,i],base,B,a,j,c,e,q,w,ec,qc,wc)
                    D[b,i] = Dout
                    power += Δv*Dout
                    absorption += Δv*Davg
                end
            end
            ws.Jbar[i,k] += fraction*J
            ws.Lstar[i,k] += fraction*L
            ws.β_eff[i,k] += fraction*beta
            ws.J_eff[i,k] += fraction*Je
            if diagnostics
                Ic[i] = ec*base + (c*qc)*B
                # 4π directions, projected area of the annulus and dν/dv.
                scale = 4π*ray.area*(tr.ν/C_LIGHT)
                ws.Λ_cont[k] += scale*c*absorption/volume[k]
                # No ray crosses the inner face of its tangent shell. That
                # chord turns inside the shell and cancels in the flux sum.
                if !inward
                    ws.luminosity[k+1] += scale*power
                elseif k > ray.first
                    ws.luminosity[k] -= scale*power
                end
            end
        end
    end
end

function _formal!(ws,coeff,model,rays,grid,χc,volume,scratch,diagnostics)
    for x in (ws.Jbar,ws.Lstar,ws.β_eff,ws.J_eff)
        fill!(x,0.0)
    end
    if diagnostics
        fill!(ws.Λ_cont,0.0)
        fill!(ws.luminosity,0.0)
    end
    (;I,D,Ic,profile) = scratch
    for ray in rays
        for i in eachindex(coeff.bg)
            @views fill!(I[:,i],coeff.bg[i])
        end
        if diagnostics
            fill!(D,0.0)
            copyto!(Ic,coeff.bg)
        end
        for leg in (-1,1)
            _leg!(ws,ray,grid,coeff,χc,volume,model,profile,I,D,Ic,leg,diagnostics)
        end
    end
    all(isfinite,ws.Jbar) && all(isfinite,ws.J_eff) && all(isfinite,ws.β_eff) ||
        error("Nonfinite H₂ intensity or diagonal response")
end
