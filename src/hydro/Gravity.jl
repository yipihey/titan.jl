"""
Newtonian and TOV/1PN General-Relativistic spherical gravity for Titan.jl v2.

Implements exact node-mass gravitational acceleration `g = G m / r²` and the
Stage-5 (`grfix`) clamp-free TOV/1PN multiplier `f_gr` with exact `r → 0` limit
and silent `NaN` domain rejection if `2 G m / (r c²) ≥ 1`.
"""
module Gravity

using ForwardDiff: value
using ..Constants: G_NEWTON, C_LIGHT

"""
TOV / 1PN general-relativistic gravity multiplier at spherical interface `r` with
enclosed mass `m`, total pressure `P_tot` (gas + radiation + turbulent), and
specific total internal energy `e_tot = e_gas + E_rad / ρ`.

Returns `f_gr = (1 + P_tot / (ρ c²)) * (1 + 4π r³ P_tot / (m c²)) * (1 + e_tot / c²) / (1 - 2 G m / (r c²))`
in the exact TOV form, with `f_gr = 1` at `r == 0` or `m == 0`, and `NaN` on horizon crossing.
"""
@inline function gr_factor(r, m, rho_f, P_tot, e_tot)
    (value(r) <= 0.0 || value(m) <= 0.0) && return one(r)
    c2 = C_LIGHT * C_LIGHT
    comp = 2.0 * G_NEWTON * m / (r * c2)
    if value(comp) >= 1.0
        return r * NaN
    end
    term_P = 1.0 + P_tot / (rho_f * c2)
    term_m = 1.0 + (4.0 * π * r^3 * P_tot) / (m * c2)
    term_e = 1.0 + e_tot / c2
    return (term_P * term_m * term_e) / (1.0 - comp)
end

"""
Gravitational acceleration `g_grav` [cm s⁻²] (positive inward) at interface `r`.
Returns zero for `:none` or planar geometry.
"""
@inline function grav_accel(r, m, rho_f, P_tot, e_tot, mode::Symbol, spherical::Bool)
    (!spherical || mode == :none || value(r) <= 0.0) && return zero(r)
    gN = G_NEWTON * m / (r * r)
    if mode == :tov_1pn
        return gN * gr_factor(r, m, rho_f, P_tot, e_tot)
    else
        return gN
    end
end

"""
Static spherical external dark-matter halo profile (`ρ_DM(r)` piecewise power-law on
`r_tab`, constant core density inside `r_tab[1]` — zero central point-mass singularity!).

Provides exact `C¹` smooth, ForwardDiff-safe enclosed mass `halo_mass(h, r)` and exact
matching gravitational potential `halo_potential(h, r)` satisfying
`dΦ_DM/dr === +G M_DM(r) / r²` everywhere so `ETOTMON` and `nkcheck` hold to machine precision.
"""
struct ExternalHalo
    r_tab::Vector{Float64}     # ascending radii [cm], r_tab[1] > 0
    rho_tab::Vector{Float64}   # DM density ρ_DM [g cm⁻³] at r_tab
    alpha::Vector{Float64}     # piecewise log-log slopes on [r_tab[i], r_tab[i+1]]
    m_tab::Vector{Float64}     # exact enclosed DM mass [g] at r_tab
    phi_tab::Vector{Float64}   # exact static potential Φ_DM [erg g⁻¹] at r_tab (Φ(∞) = 0)
end

@inline function _seg_dm(r_i::Float64, rho_i::Float64, a::Float64, r)
    q = r / r_i
    ap3 = a + 3.0
    if abs(ap3) < 1e-6
        return 4.0 * π * rho_i * (r_i^3) * log(q)
    end
    return 4.0 * π * rho_i * (r_i^3) * (q^ap3 - 1.0) / ap3
end

@inline function _seg_dphi(r_i::Float64, r_hi::Float64, rho_i::Float64, m_i::Float64, a::Float64, r)
    # Exact ∫_r^{r_hi} G * M(s) / s² ds
    ap3 = a + 3.0
    if abs(ap3) < 1e-6
        C_i = 4.0 * π * rho_i * (r_i^3)
        f_r  = (m_i + C_i * (1.0 + log(r / r_i))) / r
        f_hi = (m_i + C_i * (1.0 + log(r_hi / r_i))) / r_hi
        return G_NEWTON * (f_r - f_hi)
    end
    pref = 4.0 * π * rho_i * (r_i^3) / ap3
    A_i  = m_i - pref
    ap2  = a + 2.0
    term_A = A_i * (1.0 / r - 1.0 / r_hi)
    term_B = if abs(ap2) < 1e-6
        (pref / r_i) * log(r_hi / r)
    else
        (pref / (r_i * ap2)) * ((r_hi / r_i)^ap2 - (r / r_i)^ap2)
    end
    return G_NEWTON * (term_A + term_B)
end

function ExternalHalo(r_tab::Vector{Float64}, rho_tab::Vector{Float64})
    n = length(r_tab)
    @assert n >= 2 && length(rho_tab) == n "ExternalHalo requires ≥ 2 matching (r, rho) points"
    @assert r_tab[1] > 0.0 "ExternalHalo r_tab[1] must be strictly positive"
    for i in 1:(n - 1)
        @assert r_tab[i + 1] > r_tab[i] "ExternalHalo r_tab must be strictly ascending"
        @assert rho_tab[i] >= 0.0 && rho_tab[i + 1] >= 0.0
    end
    alpha = Vector{Float64}(undef, n - 1)
    m_tab = Vector{Float64}(undef, n)
    m_tab[1] = (4.0 * π / 3.0) * rho_tab[1] * r_tab[1]^3
    for i in 1:(n - 1)
        a = (rho_tab[i] > 0.0 && rho_tab[i + 1] > 0.0) ?
            (log(rho_tab[i + 1] / rho_tab[i]) / log(r_tab[i + 1] / r_tab[i])) : 0.0
        alpha[i] = a
        m_tab[i + 1] = m_tab[i] + _seg_dm(r_tab[i], rho_tab[i], a, r_tab[i + 1])
    end
    phi_tab = Vector{Float64}(undef, n)
    phi_tab[n] = -G_NEWTON * m_tab[n] / r_tab[n]
    for i in (n - 1):-1:1
        phi_tab[i] = phi_tab[i + 1] - _seg_dphi(r_tab[i], r_tab[i + 1], rho_tab[i], m_tab[i], alpha[i], r_tab[i])
    end
    return ExternalHalo(copy(r_tab), copy(rho_tab), alpha, m_tab, phi_tab)
end

"""Enclosed static external halo mass `M_DM(r)` [g] (`C¹` smooth, ForwardDiff-safe, `∝ r³` inside core)."""
function halo_mass(h::ExternalHalo, r)
    rv = value(r)
    rv <= 0.0 && return zero(r)
    if rv <= h.r_tab[1]
        return (4.0 * π / 3.0) * h.rho_tab[1] * r^3
    elseif rv >= h.r_tab[end]
        return h.m_tab[end] * one(r)
    end
    i = clamp(searchsortedlast(h.r_tab, rv), 1, length(h.r_tab) - 1)
    return h.m_tab[i] + _seg_dm(h.r_tab[i], h.rho_tab[i], h.alpha[i], r)
end

"""Exact static gravitational potential `Φ_DM(r)` [erg g⁻¹] satisfying `dΦ_DM/dr === +G M_DM(r)/r²`."""
function halo_potential(h::ExternalHalo, r)
    rv = value(r)
    if rv <= h.r_tab[1]
        return h.phi_tab[1] - (2.0 * π / 3.0) * G_NEWTON * h.rho_tab[1] * (h.r_tab[1]^2 - r^2)
    elseif rv >= h.r_tab[end]
        return -G_NEWTON * h.m_tab[end] / r
    end
    i = clamp(searchsortedlast(h.r_tab, rv), 1, length(h.r_tab) - 1)
    return h.phi_tab[i + 1] - _seg_dphi(h.r_tab[i], h.r_tab[i + 1], h.rho_tab[i], h.m_tab[i], h.alpha[i], r)
end

# At fixed radii, U = sum_j M_j phi_j with nodal masses M_j and
# phi_j = -G m_j/r_j + phi_halo. Adding mass to cell k affects the two
# half weights AND all enclosed masses exterior to k.
@inline function nodal_potential(r,m,h)
    self = value(r) > 0 ? -G_NEWTON*m/r : zero(m)
    return h === nothing ? self : self + halo_potential(h,r)
end

# Quadratic part of the fixed-grid binding energy on a state increment.
# Each shell contributes half its mass to each adjacent node. The
# origin has no self term and a static halo contributes only linearly.
@inline function binding_quadratic(k,r,m,reference,delta_mass)
    left = k == 1 ? zero(delta_mass) : (m[k]-reference[k])/r[k]
    right = (m[k+1]-reference[k+1])/r[k+1]
    -(G_NEWTON/2)*delta_mass*(left+right)
end

# Difference of adjacent cell derivatives of U. The nonlocal sums
# telescope. The central node has no self term, even if r[1] has drifted.
@inline function potential_jump(r,m,j,M,h)
    left = j == 2 ? (h === nothing ? zero(M) : halo_potential(h,r[1])) :
           nodal_potential(r[j-1],m[j-1],h)
    right = nodal_potential(r[j+1],m[j+1],h)
    return (right-left)/2 + G_NEWTON*M/r[j]
end

@inline function outer_specific_energy(ri,ro,mi,mo,dm,h)
    return (nodal_potential(ri,mi,h)+nodal_potential(ro,mo,h))/2 -
           G_NEWTON*dm/(2ro)
end

# Partition the signed residual power D between momentum and gas energy.
# Minimize force² + (heat/cs)² subject to u*force + heat = D. Use the
# face inertia weights for cs². No division by u at a stationary face.
@inline function split_work(gap,u,cs2)
    scale = gap/(u*u+cs2)
    return u*scale, cs2*scale
end

# The remaining thermal correction has equal specific power on both sides.
function add_gravity_work!(R,L,r,m,u,dm,flux,h,cs=nothing,forces=nothing)
    @inbounds for j in 2:length(dm)
        M = (dm[j-1]+dm[j])/2
        enclosed = h === nothing ? m[j] : m[j]+halo_mass(h,r[j])
        g = grav_accel(r[j],enclosed,0.0,0.0,0.0,:newtonian,true)
        gap = flux[j]*potential_jump(r,m,j,M,h) - M*u[j]*g
        if cs !== nothing
            cs2 = (dm[j-1]*cs[j-1]^2 + dm[j]*cs[j]^2)/(2M)
            force, gap = split_work(gap,u[j],cs2)
            R[(j-1)*L.neqn+L.iu] += force
            if forces !== nothing
                forces.gravity[j-1] -= value(force/M)
                forces.net[j-1] -= value(force/M)
            end
        end
        left = gap * (dm[j-1]/(dm[j-1]+dm[j]))
        R[(j-2)*L.neqn+L.it] += left
        R[(j-1)*L.neqn+L.it] += gap-left
    end
    nothing
end

export gr_factor, grav_accel, ExternalHalo, halo_mass, halo_potential

end # module Gravity
