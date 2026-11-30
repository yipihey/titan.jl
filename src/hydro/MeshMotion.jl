"""
Geometry helpers, ALE mesh equations (`:eulerian`, `:lagrangian`, `:prescribed`,
opt-in `:adaptive` Dorfi-Drury equidistribution), and van Leer monotone advection.

Conventions:
- Planar (`geometry == :planar`):    area `A(r) = 1`,     volume `ΔV_k = r[k+1] - r[k]`.
- Spherical (`geometry == :spherical`): area `A(r) = 4π r²`, volume `ΔV_k = (4π/3)(r[k+1]³ - r[k]³)`.
"""
module MeshMotion

using ForwardDiff: value
using ..Config: MeshConfig

@inline is_spherical(cfg::MeshConfig) = cfg.geometry == :spherical

@inline function face_area(r, spherical::Bool)
    return spherical ? (4.0 * π) * r * r : one(r)
end

@inline function zone_volume(r_in, r_out, spherical::Bool)
    if spherical
        # Cancellation-free (4π/3)(r_out³ - r_in³) = (4π/3)(r_out - r_in)(r_out² + r_out*r_in + r_in²)
        return (4.0 * π / 3.0) * (r_out - r_in) * (r_out * r_out + r_out * r_in + r_in * r_in)
    else
        return r_out - r_in
    end
end

"""
Harmonic van Leer slope for zone `k` in `1:nz` (zero at boundary zones `k = 1, nz`
or across extrema). AD-safe with respect to both `q` and `r`.
"""
@inline function vanleer_slope(q, rc, k::Int, nz::Int)
    (k <= 1 || k >= nz) && return zero(q[k]) / one(rc[k])
    dm = (q[k] - q[k - 1]) / (rc[k] - rc[k - 1])
    dp = (q[k + 1] - q[k]) / (rc[k + 1] - rc[k])
    if value(dm) * value(dp) > 0.0
        return 2.0 * dm * dp / (dm + dp)
    else
        return zero(dm)
    end
end

"""
Second-order van Leer upwinded face value at interior interface `j ∈ 2:nz`
given advection velocity `v_adv = u_rel[j] = u[j] - u_grid[j]`.
"""
@inline function vanleer_face(q, r, rc, v_adv, j::Int, nz::Int)
    if value(v_adv) >= 0.0
        # Upwind zone is j - 1
        s = vanleer_slope(q, rc, j - 1, nz)
        return q[j - 1] + s * (r[j] - rc[j - 1])
    else
        # Upwind zone is j
        s = vanleer_slope(q, rc, j, nz)
        return q[j] - s * (rc[j] - r[j])
    end
end

"""
First-order upwind face value at interface `j ∈ 2:nz` (useful for high-Mach tests
or momentum advection where monotonicity is critical).
"""
@inline function upwind_face(q, v_adv, j::Int)
    return value(v_adv) >= 0.0 ? q[j - 1] : q[j]
end

"""
Optional Dorfi & Drury (1987) smoothed equidistribution monitor `M_k` for `:adaptive` mode.
Pure function with zero global state.
"""
function adaptive_monitor(r, rho, T, E_tot; gmax::Float64 = 10.0, alpha::Float64 = 1.5)
    nz = length(rho)
    M = ones(Float64, nz)
    for k in 2:(nz - 1)
        dlnr = log(max(r[k + 1], 1e-30) / max(r[k], 1e-30))
        dlnr > 0 || continue
        g_rho = abs(log(max(rho[k + 1], 1e-99) / max(rho[k - 1], 1e-99))) / (2.0 * dlnr)
        g_T   = abs(log(max(T[k + 1], 1e-99) / max(T[k - 1], 1e-99))) / (2.0 * dlnr)
        g_E   = abs(log(max(E_tot[k + 1], 1e-99) / max(E_tot[k - 1], 1e-99))) / (2.0 * dlnr)
        G2 = g_rho^2 + g_T^2 + g_E^2
        M[k] = sqrt(1.0 + (G2 * gmax^2) / (G2 + gmax^2))
    end
    # Spatial smoothing (Dorfi-Drury tridiagonal filter, 2 passes)
    Ms = copy(M)
    c = alpha * (alpha + 1.0)
    for _ in 1:2
        Ms[1] = M[1]
        Ms[nz] = M[nz]
        for k in 2:(nz - 1)
            Ms[k] = (M[k] + c * 0.5 * (M[k - 1] + M[k + 1])) / (1.0 + c)
        end
        copyto!(M, Ms)
    end
    return M
end

export is_spherical, face_area, zone_volume, vanleer_slope, vanleer_face, upwind_face, adaptive_monitor

end # module MeshMotion
