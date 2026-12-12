"""
Conservative implicit turbulent species mixing for Titan.jl v2.

Solves the finite-volume diffusion equation:
    (m_k Y_k^{n+1} - m_k Y_k^n) / Δt = F_{k+1/2} - F_{k-1/2},
    F_j = A_j ρ_j D_j (Y_j - Y_{j-1}) / (r_{c,j} - r_{c,j-1}),   D_j = (1/3) α_D ℓ_j w_j,
using an unconditionally stable, positivity-preserving tridiagonal Backward-Euler solve
that conserves total species mass `Σ_k m_k Y_{s,k}` to machine precision.
"""
module Mixing

using LinearAlgebra
using ..Config: TitanConfig
using ..TDC: _tdc_par, tdc_dmix
using ..State: SimState
using ..MeshMotion: is_spherical, face_area, zone_volume

"""
    mix_field!(Y, st, ell, cfg, dt)

Conservatively diffuse a `(ns × nz)` abundance matrix `Y` (e.g., `st.Y_nuc` or `st.x_chem`)
over `dt` using TDC turbulent velocity `st.w` and mixing length `ell` (length `nz + 1`).
This standalone backward Euler problem uses max(w, 0). The coupled
residual uses a differentiable onset and solves mixing with the other rows.
"""
function mix_field!(Y::Matrix{Float64}, st::SimState, ell::AbstractVector{Float64},
                    cfg::TitanConfig, dt::Float64)
    ns, nz = size(Y)
    (ns == 0 || nz <= 1 || dt <= 0.0 || !cfg.convection.enabled) && return Y

    sph = is_spherical(cfg.mesh)
    dm  = Vector{Float64}(undef, nz)
    rc  = Vector{Float64}(undef, nz)
    @inbounds for k in 1:nz
        dm[k] = st.rho[k] * zone_volume(st.r[k], st.r[k + 1], sph)
        rc[k] = 0.5 * (st.r[k] + st.r[k + 1])
    end

    # Interface diffusion conductances C_j = dt * A_j * ρ_j * D_j / Δr_{c,j} [g]
    C = zeros(Float64, nz + 1)
    par = _tdc_par(cfg)
    @inbounds for j in 2:nz
        wj = max(st.w[j], 0.0)
        wj == 0.0 && continue
        Aj   = face_area(st.r[j], sph)
        ρj   = 0.5 * (st.rho[j - 1] + st.rho[j])
        Dj   = tdc_dmix(wj, ell[j], par)
        drc  = max(rc[j] - rc[j - 1], 1e-30)
        C[j] = dt * Aj * ρj * Dj / drc
    end

    # Tridiagonal matrix M * Y_new = dm .* Y_old (symmetric positive definite M-matrix!)
    dl = Vector{Float64}(undef, nz - 1)
    d  = Vector{Float64}(undef, nz)
    du = Vector{Float64}(undef, nz - 1)
    @inbounds for k in 1:nz
        d[k] = dm[k] + C[k] + C[k + 1]
    end
    @inbounds for k in 1:(nz - 1)
        dl[k] = -C[k + 1]
        du[k] = -C[k + 1]
    end
    F = lu(Tridiagonal(dl, d, du))
    rhs = Vector{Float64}(undef, nz)
    sol = Vector{Float64}(undef, nz)
    @inbounds for s in 1:ns
        for k in 1:nz
            rhs[k] = dm[k] * Y[s, k]
        end
        ldiv!(sol, F, rhs)
        for k in 1:nz
            Y[s, k] = max(sol[k], 0.0)
        end
    end
    return Y
end

export mix_field!

end # module Mixing
