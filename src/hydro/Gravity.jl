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

export gr_factor, grav_accel

end # module Gravity
