# Exact Sod Riemann solution (shared by test_phase1.jl and scripts/av_shock_metrics.jl)
using ForwardDiff
function _sod_exact(x::Float64, t::Float64; x0 = 0.5, γ = 1.4,
                    ρL = 1.0, pL = 1.0, ρR = 0.125, pR = 0.1)
    cL = sqrt(γ * pL / ρL)
    cR = sqrt(γ * pR / ρR)
    # Solve for star pressure p* via Newton
    AL = 2 / ((γ + 1) * ρL); BL = (γ - 1) / (γ + 1) * pL
    AR = 2 / ((γ + 1) * ρR); BR = (γ - 1) / (γ + 1) * pR
    fL(p) = p > pL ? (p - pL) * sqrt(AL / (p + BL)) : (2cL / (γ - 1)) * ((p / pL)^((γ - 1) / (2γ)) - 1)
    fR(p) = p > pR ? (p - pR) * sqrt(AR / (p + BR)) : (2cR / (γ - 1)) * ((p / pR)^((γ - 1) / (2γ)) - 1)
    p = 0.3
    for _ in 1:40
        g(q) = fL(q) + fR(q)
        dg = ForwardDiff.derivative(g, p)
        p -= g(p) / dg
    end
    u_star = 0.5 * (fR(p) - fL(p))
    ρ_starL = ρL * (p / pL)^(1 / γ)
    ρ_starR = ρR * ((p / pR + (γ - 1) / (γ + 1)) / ((γ - 1) / (γ + 1) * p / pR + 1))
    S_shock = cR * sqrt((γ + 1) / (2γ) * p / pR + (γ - 1) / (2γ))
    c_starL = cL * (p / pL)^((γ - 1) / (2γ))
    s = (x - x0) / t
    if s < -cL
        return (ρL, 0.0, pL)
    elseif s < u_star - c_starL
        u = 2 / (γ + 1) * (cL + s)
        c = 2 / (γ + 1) * (cL - 0.5 * (γ - 1) * s)
        return (ρL * (c / cL)^(2 / (γ - 1)), u, pL * (c / cL)^(2γ / (γ - 1)))
    elseif s < u_star
        return (ρ_starL, u_star, p)
    elseif s < S_shock
        return (ρ_starR, u_star, p)
    else
        return (ρR, 0.0, pR)
    end
end

