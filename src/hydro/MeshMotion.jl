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
    vdm = value(dm); vdp = value(dp)
    if (vdm > 0.0 && vdp > 0.0) || (vdm < 0.0 && vdp < 0.0)
        s = abs(vdm) + abs(vdp)
        if !(1.0e-100 < s < 1.0e100)
            sc = ldexp(1.0, clamp(-exponent(s), -900, 900))
            dms = dm * sc
            dps = dp * sc
            return 2.0 * dm * (dps / (dms + dps))
        end
        return 2.0 * dm * dp / (dm + dp)
    else
        return zero(dm)
    end
end

"""
Face-monotone harmonic van Leer slope for zone `k` in `1:nz` on arbitrary non-uniform
or spherical meshes `r[1:nz+1]` with zone centroids `rc[1:nz]` (Mignone 2014, JCP 270, 784).

Uses the face-bounded one-sided slopes `g_L = (q[k] - q[k-1]) / (rc[k] - r[k])` and
`g_R = (q[k+1] - q[k]) / (r[k+1] - rc[k])`:
- On uniform grids (`rc[k] - r[k] = r[k+1] - rc[k] = Δr/2`), `g_L = 2 dm` and `g_R = 2 dp`,
  reducing identically to the standard van Leer slope `2 dm dp / (dm + dp)`.
- On stretched / spherical grids where `rc[k] - r[k] > 0.5 (rc[k] - rc[k-1])`, both
  reconstructed face states `q(r[k]⁺) = q[k] - s (rc[k] - r[k])` and
  `q(r[k+1]⁻) = q[k] + s (r[k+1] - rc[k])` remain strict convex combinations of
  `(q[k-1], q[k])` and `(q[k], q[k+1])` (strictly TVD and positivity-preserving,
  eliminating negative reconstructed densities/energies across evacuated cavity cliffs)
  while preserving 2nd-order spatial accuracy on smooth stretched meshes.
"""
@inline function vanleer_slope(q, r, rc, k::Int, nz::Int)
    (k <= 1 || k >= nz) && return zero(q[k]) / (one(rc[k]) * one(r[k]))
    gl = (q[k] - q[k - 1]) / (rc[k] - r[k])
    gr = (q[k + 1] - q[k]) / (r[k + 1] - rc[k])
    vgl = value(gl); vgr = value(gr)
    if (vgl > 0.0 && vgr > 0.0) || (vgl < 0.0 && vgr < 0.0)
        s = abs(vgl) + abs(vgr)
        if !(1.0e-100 < s < 1.0e100)
            sc = ldexp(1.0, clamp(-exponent(s), -900, 900))
            gls = gl * sc
            grs = gr * sc
            return gl * (grs / (gls + grs))
        end
        return gl * gr / (gl + gr)
    else
        return zero(gl)
    end
end

"""
Second-order face-monotone van Leer upwinded face value at interior interface `j ∈ 2:nz`
given advection velocity `v_adv = u_rel[j] = u[j] - u_grid[j]`.
"""
@inline function vanleer_face(q, r, rc, v_adv, j::Int, nz::Int)
    if value(v_adv) >= 0.0
        # Upwind zone is j - 1
        s = vanleer_slope(q, r, rc, j - 1, nz)
        return q[j - 1] + s * (r[j] - rc[j - 1])
    else
        # Upwind zone is j
        s = vanleer_slope(q, r, rc, j, nz)
        return q[j] - s * (rc[j] - r[j])
    end
end

"""
Bounded van Leer reconstruction for material advection on graded grids.
The harmonic slope in `vanleer_face` assumes equal distances to the face
for its bound. Here the reconstruction weights use the actual distances.
For monotone data and an interior face between the centres, both weights
have the same sign. Their normalized ratio interpolates the two averages.
Source cell k, downstream neighbour d, upstream neighbour u.
"""
@inline function graded_face(q,r,rc,v,j,n)
    direction = value(v)>=0 ? 1 : -1
    k = direction==1 ? j-1 : j
    (k==1 || k==n) && return q[k]
    d,u = k+direction,k-direction
    upstream = (q[k]-q[u])/(rc[k]-rc[u])
    downstream = (q[d]-q[k])/(rc[d]-rc[k])
    a,b = value(upstream),value(downstream)
    ((a>0 && b>0) || (a<0 && b<0)) || return q[k]
    # Multiply both weights by a common scale by taking the ratio
    # of the smaller to the larger. Avoid forming a product of slopes.
    left = r[j]-rc[k]
    right = rc[d]-r[j]
    if abs(a)<=abs(b)
        x,y = left*(upstream/downstream),right
    else
        x,y = left,right*(downstream/upstream)
    end
    # Both have the same sign. Evaluate from the nearer endpoint in
    # abundance to retain a small complement when x/(x+y) rounds to 1.
    delta = q[d]-q[k]
    abs(value(x))<=abs(value(y)) ? q[k]+delta*(x/(x+y)) : q[d]-delta*(y/(x+y))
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

"""
Compute smooth per-step ALE interface velocities `u_grid` [cm s⁻¹] for `:adaptive` mesh mode
from the Dorfi & Drury (1987) smoothed equidistribution monitor `adaptive_monitor`.
Equidistributes in stretched log-radius `ξ = log(r + r_core)` for spherical geometry (preserving
multi-decade dynamic range when `M_k ≡ 1`) and linear `r` for planar geometry, clamping per-step
displacement to `max_disp_frac` of neighboring cell widths so zones never tangle or invert.
"""
function adaptive_grid_velocity(r::AbstractVector{Float64}, rho::AbstractVector{Float64},
                                T::AbstractVector{Float64}, E_tot::AbstractVector{Float64},
                                dt::Float64;
                                spherical::Bool = true,
                                fix_inner::Bool = true,
                                fix_outer::Bool = true,
                                tau_factor::Float64 = 5.0,
                                max_disp_frac::Float64 = 0.20,
                                gmax::Float64 = 10.0,
                                alpha::Float64 = 1.5)
    nz = length(rho)
    nb = nz + 1
    ug = zeros(Float64, nb)
    (nz < 2 || !(dt > 0.0)) && return ug
    M = adaptive_monitor(r, rho, T, E_tot; gmax, alpha)
    r_core = spherical ? max(r[1], r[2] - r[1], 1.0e-30) : 0.0
    ξ = Vector{Float64}(undef, nb)
    @inbounds for j in 1:nb
        ξ[j] = spherical ? log(r[j] + r_core) : r[j]
    end
    Icum = zeros(Float64, nb)
    @inbounds for k in 1:nz
        dξ = max(ξ[k + 1] - ξ[k], 0.0)
        Icum[k + 1] = Icum[k] + M[k] * dξ
    end
    Itot = Icum[nb]
    Itot > 0.0 || return ug
    inv_tau = 1.0 / (max(tau_factor, 1.0) * dt)
    j_lo = fix_inner ? 2 : 1
    j_hi = fix_outer ? nz : nb
    @inbounds for j in j_lo:j_hi
        if j == 1 || j == nb
            ug[j] = 0.0
            continue
        end
        target_I = Itot * (j - 1) / nz
        idx = clamp(searchsortedlast(Icum, target_I), 1, nz)
        dI = Icum[idx + 1] - Icum[idx]
        frac = dI > 0.0 ? (target_I - Icum[idx]) / dI : 0.0
        ξ_t = ξ[idx] + frac * (ξ[idx + 1] - ξ[idx])
        r_t = spherical ? (exp(ξ_t) - r_core) : ξ_t
        dr_max = max_disp_frac * min(r[j] - r[j - 1], r[j + 1] - r[j])
        dr_step = clamp(r_t - r[j], -dr_max, dr_max)
        ug[j] = dr_step * inv_tau
    end
    return ug
end

export is_spherical, face_area, zone_volume, vanleer_slope, vanleer_face, graded_face, upwind_face, adaptive_monitor, adaptive_grid_velocity

end # module MeshMotion
