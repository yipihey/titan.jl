# One alternative *initial condition* for a diffuse z19 cloud. No force
# term or extra pressure is added to the evolution equations.
function _supported_core!(st,cfg,halo,curves,match_msun)
    cfg.hydro.gravity === :newtonian && cfg.mesh.mode === :eulerian &&
        cfg.mesh.geometry === :spherical && cfg.mesh.regular_centre &&
        halo !== nothing || throw(ArgumentError("Core fit requires a Newtonian fixed grid and halo"))
    # Match at the first face enclosing the requested gas mass. Hold its
    # mass, the exterior state and the interface geometry fixed.
    n = searchsortedfirst(st.m,match_msun*M_SUN)-1
    1 <= n < st.nz || throw(ArgumentError("Match mass must leave an exterior pressure sample"))
    target = st.m[n+1]
    weight = zeros(n)
    # At fixed K = P/rho and gravity, pressure is p_out + f * weight.
    # Enclosed mass is affine in f, so the only unknown normalization
    # follows from mass conservation. Re-evaluate K and weight on each pass.
    for iteration in 1:precision(Float64)
        old = build_old_stage(st,cfg)
        exterior = old.p_gas[n+1]
        overburden = intercept = slope = 0.0
        for k in n:-1:1
            r = st.r[k+1]
            g = G_NEWTON*(st.m[k+1]+halo_mass(halo,r))/r^2
            overburden += g*(old.dm[k]+old.dm[k+1])/(8π*r^2)
            weight[k] = overburden
            intercept += old.dm[k]/old.p_gas[k]
            slope += overburden*(old.dm[k]/old.p_gas[k])
        end
        fraction = (target-exterior*intercept)/slope
        isfinite(fraction) && fraction>0 || error("No positive support for selected core")
        mass = change = 0.0
        for k in 1:n
            pressure = exterior + fraction*weight[k]
            ratio = pressure/old.p_gas[k]
            change = max(change,abs(ratio-1))
            st.rho[k] *= ratio
            mass += st.rho[k]*old.dV[k]
            if k<n
                st.m[k+1] = mass
            end
        end
        for k in 1:n
            _sample_gas!(st,k,curves,cfg.microphysics.x_primordial)
        end
        # Only a roundoff test on the initialization. Bound iteration
        # work to one pass per significand bit and reject a stalled fit.
        if change<=32eps(Float64) && abs(mass/target-1)<=32eps(Float64)
            0 < fraction <= 1 || error("Requested core requires super-gravitational pressure support")
            return (;n,fraction,iteration)
        end
    end
    error("Core fit did not converge")
end

# At the first measured velocity use the radius corresponding to its
# enclosed mass. Within an initialized shell mass is linear in volume.
function _mass_radius(st,m)
    j = searchsortedfirst(st.m,m)
    2 <= j <= length(st.m) || throw(ArgumentError("Velocity anchor outside cloud"))
    a,b = st.r[j-1],st.r[j]
    t = (m-st.m[j-1])/(st.m[j]-st.m[j-1])
    cbrt(a^3 + t*((b-a)*(a^2+a*b+b^2)))
end
