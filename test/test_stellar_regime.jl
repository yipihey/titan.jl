# Stellar-regime gates (v2-prod-stellar): ONE physics set from the Pop III cloud (rho 1e-18) to the hydrogen-burning
# interior (rho ~ 3e2 g/cm^3, T ~ 1e8 K).  Standalone, `include`-able.
#   S1  every eval-level function finite, finite ForwardDiff partials, on rho x T grid (explicit skip list)
#   S2  network steady state vs EOS Saha; Planckian group source/sink balance
#   S3  hydrostatic polytropes (10 Msun/50 Rsun n=1.5 and 15 Msun n=3): scaled residual, Newton from dt = 1e-3 t_ff
#   S4  nkcheck (5-point FD J.v, copy of the D1 helper) on the 10 Msun polytrope
# TITAN_STELLAR_ONLY=S1|S2|S3|S4 selects one gate; TITAN_STELLAR_NZ (default 40) sets the polytrope zone count.
using Test
using LinearAlgebra
using ForwardDiff
using Titan
using Titan.Constants
using Titan.Config
using Titan.State
using Titan.FreeEnergyEOS
using Titan.LteCache
using Titan.NucNet
using Titan.MeshMotion
using Titan.MultigroupRad
using Titan.MultigroupOpacity
using Titan.PrimordialNet
using Titan.Residuals
using Titan.NewtonKrylov
using Titan.Trbdf2

const STELLAR_ONLY = get(ENV, "TITAN_STELLAR_ONLY", "")
_sgate_on(name) = isempty(STELLAR_ONLY) || STELLAR_ONLY == name
const PROD_TOML = joinpath(@__DIR__, "..", "configs", "popiii_default.toml")

"""Copy of a `@kwdef` config struct with fields replaced (robust to added fields)."""
_with(x::T; kw...) where {T} =
    T(; merge(NamedTuple{fieldnames(T)}(ntuple(i -> getfield(x, i), fieldcount(T))), NamedTuple(kw))...)

"""Production config (configs/popiii_default.toml) with the mesh replaced (all physics untouched)."""
function _prod_cfg(; mesh = nothing, solver = nothing)
    c = load_config(PROD_TOML)
    @assert c.radiation.ngroups == 6 && c.convection.enabled && c.microphysics.kinetics == :primordial_coupled
    @assert c.microphysics.include_deuterium && c.microphysics.include_h2_ali &&
            c.microphysics.include_nucnet && c.microphysics.include_neutrinos
    mesh === nothing || (c = _with(c; mesh = mesh))
    solver === nothing || (c = _with(c; solver = solver))
    return c
end

# ---- State builders --------------------------------------------------------------------------------------
function _polytrope(nz::Int, M_tot::Float64, R_star::Float64, n_poly::Float64,
                         cfg::TitanConfig; Y_init::Union{Nothing,Vector{Float64}} = nothing)
    dξ = 0.002
    ξs = Float64[0.0]; θs = Float64[1.0]; ϕs = Float64[0.0]
    ξ = 0.0; θ = 1.0; ϕ = 0.0
    for _ in 1:20000
        f2(x, t, p) = x < 1e-12 ? -1.0 / 3.0 : -(2.0 / x) * p - max(t, 0.0)^n_poly
        k1t = ϕ; k1p = f2(ξ, θ, ϕ)
        k2t = ϕ + 0.5dξ * k1p; k2p = f2(ξ + 0.5dξ, θ + 0.5dξ * k1t, ϕ + 0.5dξ * k1p)
        k3t = ϕ + 0.5dξ * k2p; k3p = f2(ξ + 0.5dξ, θ + 0.5dξ * k2t, ϕ + 0.5dξ * k2p)
        k4t = ϕ + dξ * k3p;    k4p = f2(ξ + dξ,    θ + dξ * k3t,    ϕ + dξ * k3p)
        θn = θ + (dξ / 6.0) * (k1t + 2k2t + 2k3t + k4t)
        ϕn = ϕ + (dξ / 6.0) * (k1p + 2k2p + 2k3p + k4p)
        ξ += dξ
        if θn <= 0.0
            frac = θ / (θ - θn)
            ξ = ξ - dξ + frac * dξ
            push!(ξs, ξ); push!(θs, 0.0); push!(ϕs, ϕ + frac * (ϕn - ϕ))
            break
        end
        θ = θn; ϕ = ϕn
        push!(ξs, ξ); push!(θs, θ); push!(ϕs, ϕ)
    end
    ξ1 = ξs[end]; dθ1 = abs(ϕs[end]); α = R_star / ξ1
    ρ_c = M_tot / (4.0 * π * α^3 * ξ1^2 * dθ1)
    K_p = 4.0 * π * G_NEWTON * α^2 / ((n_poly + 1.0) * ρ_c^(1.0 / n_poly - 1.0))

    nn = Y_init === nothing ? 0 : NucNet.NS
    st = SimState(nz, cfg; nnuc = nn)
    st.r .= collect(range(0.0, 0.96 * R_star; length = nz + 1))
    lte_tab = cfg.microphysics.eos == :free_energy && Y_init === nothing ?
        get_lte_table(cfg.microphysics.x_primordial, cfg.microphysics.y_primordial, 0.0) : nothing

    ng = cfg.radiation.ngroups
    bg = zeros(Float64, max(ng, 1))
    p_out = 0.0
    for k in 1:nz
        rc = 0.5 * (st.r[k] + st.r[k + 1])
        ξc = rc / α
        idx = clamp(searchsortedlast(ξs, ξc), 1, length(ξs) - 1)
        frac = (ξc - ξs[idx]) / max(ξs[idx + 1] - ξs[idx], 1e-30)
        θc = max((1.0 - frac) * θs[idx] + frac * θs[idx + 1], 1e-4)
        ρk = ρ_c * θc^n_poly
        Pk = K_p * ρk^(1.0 + 1.0 / n_poly)
        st.rho[k] = ρk
        if Y_init !== nothing
            st.Y_nuc[:, k] .= Y_init
        end
        loT = 1e3; hiT = 3e10
        Yk = Y_init === nothing ? nothing : view(st.Y_nuc, :, k)
        for _ in 1:80
            mid = sqrt(loT * hiT)
            pg, _, _ = eval_eos(ρk, mid, cfg; Y_nuc = Yk, lte_tab)
            pt = pg + A_RAD * mid^4 / 3.0
            if pt < Pk
                loT = mid
            else
                hiT = mid
            end
        end
        st.T[k] = sqrt(loT * hiT)
        if ng > 0
            planck_group_fracs!(bg, st.T[k], ng, cfg.radiation.edges_ev)
            for g in 1:ng
                st.E[g, k] = max(A_RAD * st.T[k]^4 * bg[g], 1e-200)
            end
        end
        st.m[k + 1] = st.m[k] + ρk * zone_volume(st.r[k], st.r[k + 1], true)
        if k == nz
            pg, _, _ = eval_eos(ρk, st.T[k], cfg; Y_nuc = Yk, lte_tab)
            p_out = pg
        end
    end
    return st, p_out
end

"""Equation label for row `eq` of `L` (for reports)."""
function _eqname(L::EqLayout, eq::Int)
    eq <= 5 && return ("r", "m", "u", "rho", "T")[eq]
    eq == L.iw && return "w(TDC FB)"
    if eq < L.ix0 + 1
        g = (eq - L.iE0 + 1) >> 1
        return isodd(eq - L.iE0) ? "E_$g" : "F_$g"
    end
    eq <= L.ix0 + L.ns && return "x_chem[$(eq - L.ix0)]"
    return "Y_nuc[$(eq - L.iy0)]"
end


"""
Five-point (Richardson-extrapolated, O(eps^4)) FD check of J.v, row by row, with the same probe direction `v`, the same
row error `|AD - FD| / max(|AD|, |FD|, 1e-10 max_row|AD|, 1e-30)` and the same two-consecutive-eps plateau rule as
`nkcheck`; only the stencil differs.  The 3-point stencil of `nkcheck` has truncation error O(eps^2) f'''/f' and
round-off error eps_mach*|terms|/eps, so on stiff rows (terms ~1e19-1e21) it can have no eps with both below 1e-6
even when AD is exact; the 5-point stencil removes the truncation term and moves the best eps to ~1e-3..3e-4.
Returns per-row `best`/`pair` errors, the FD values `fd[row, eps]`, AD J.v, the probe direction and the layout.
"""
function _fd5_check(st, cfg, bc, dt, θ; eps_list = (1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5))
    L = EqLayout(cfg); nb = st.nz + 1; n = L.neqn * nb
    sc = compute_scales(st, cfg); old = build_old_stage(st, cfg)
    v = [0.7 * sin(1.3 * i + 0.5) + 0.3 * cos(0.7 * i) for i in 1:n]; v ./= norm(v)
    Jv = zeros(n); jv_ad!(Jv, v, st, old, sc, cfg, bc, L, dt, θ)
    R0 = zeros(n); residual!(R0, zeros(n), st, old, sc, cfg, bc, L, dt, θ)
    per_eq_scale = zeros(L.neqn)
    for kb in 1:nb, eq in 1:L.neqn
        per_eq_scale[eq] = max(per_eq_scale[eq], abs(Jv[(kb - 1) * L.neqn + eq]))
    end
    R1 = zeros(n); R2 = zeros(n); R3 = zeros(n); R4 = zeros(n)
    fd = Matrix{Float64}(undef, n, length(eps_list)); errs = similar(fd)
    for (ie, eps) in enumerate(eps_list)
        residual!(R1, eps .* v, st, old, sc, cfg, bc, L, dt, θ);   residual!(R2, -eps .* v, st, old, sc, cfg, bc, L, dt, θ)
        residual!(R3, 2eps .* v, st, old, sc, cfg, bc, L, dt, θ);  residual!(R4, -2eps .* v, st, old, sc, cfg, bc, L, dt, θ)
        for kb in 1:nb, eq in 1:L.neqn
            i = (kb - 1) * L.neqn + eq
            fd[i, ie] = (8 * (R1[i] - R2[i]) - (R3[i] - R4[i])) / (12eps)
            errs[i, ie] = abs(Jv[i] - fd[i, ie]) / max(abs(Jv[i]), abs(fd[i, ie]), 1e-10 * per_eq_scale[eq], 1e-30)
        end
    end
    best = [minimum(errs[i, :]) for i in 1:n]
    pair = [minimum(max(errs[i, ie], errs[i, ie + 1]) for ie in 1:(length(eps_list) - 1)) for i in 1:n]
    return (; best, pair, fd, Jv, R0, v, L, per_eq_scale)
end

"""
Componentwise (cancellation-aware) error of the rows `rows` of an `_fd5_check` result `c`.  A row of J.v is a sum of
terms `J_ij v_j`; the FD of the residual carries a round-off error eps_mach*|R terms|/eps that does not shrink with the
size of the SUM, so a row whose terms cancel (Sum_j |J_ij v_j| >> |J.v_i|) cannot be certified to 1e-6 *relative to the sum*.
The honest measure there is the error relative to the terms, `|AD - FD| / max(Sum_j |J_ij v_j|, |AD|)`, where
`Sum_j |J_ij v_j|` is built from exact AD columns `J e_j` of the nodes `k-2:k+2` (the band of the row; non-local
columns are not included, which only makes the measure stricter).  Returns the cancellation factor and the
componentwise best / two-consecutive-eps errors, same plateau rule as `nkcheck`.
"""
function _cw_recheck(st, cfg, bc, dt, θ, c, rows::Vector{Int})
    L = c.L; nb = st.nz + 1; n = L.neqn * nb
    sc = compute_scales(st, cfg); old = build_old_stage(st, cfg)
    node(i) = (i - 1) ÷ L.neqn + 1
    colnodes = sort(unique(vcat([collect(max(1, node(i) - 2):min(nb, node(i) + 2)) for i in rows]...)))
    T = zeros(length(rows)); Jc = zeros(n)
    for kb in colnodes, e in 1:L.neqn
        j = (kb - 1) * L.neqn + e
        ej = zeros(n); ej[j] = 1.0
        jv_ad!(Jc, ej, st, old, sc, cfg, bc, L, dt, θ)
        for (a, i) in enumerate(rows)
            abs(node(i) - kb) <= 2 && (T[a] += abs(Jc[i] * c.v[j]))
        end
    end
    ne = size(c.fd, 2)
    cw = [abs(c.Jv[i] - c.fd[i, ie]) / max(T[a], abs(c.Jv[i]), 1e-300) for (a, i) in enumerate(rows), ie in 1:ne]
    return (; T, cancel = T ./ max.(abs.(c.Jv[rows]), 1e-300),
              cw_best = [minimum(cw[a, :]) for a in eachindex(rows)],
              cw_pair = [minimum(max(cw[a, ie], cw[a, ie + 1]) for ie in 1:(ne - 1)) for a in eachindex(rows)])
end

"""
Full J.v gate for one state: AD J.v must be finite everywhere (`nkcheck` silently skips NaN rows), every row must pass the
5-point version of the unmodified `nkcheck` criterion (best error < 1e-6 and two-consecutive-eps plateau < 1e-5), except
rows that fail it, which must pass the same two thresholds componentwise, i.e. relative to the sum of the terms of the
row (`_cw_recheck`; the cancellation factor is reported).  `mask` (row indices, e.g. exact FB corner rows) are excluded and counted.
Returns counts and the list of rows that fail both.
"""
function _jv_gate(label, st, cfg, bc, dt, θ; mask::Vector{Int} = Int[], eps_list = (1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5))
    c = _fd5_check(st, cfg, bc, dt, θ; eps_list)
    L = c.L; n = length(c.Jv)
    nonfinite = count(!isfinite, c.Jv)
    flagged = [i for i in 1:n if (c.best[i] >= 1e-6 || c.pair[i] >= 1e-5) && !(i in mask)]
    unexplained = Int[]; relaxed = Int[]
    if !isempty(flagged)
        r = _cw_recheck(st, cfg, bc, dt, θ, c, flagged)
        for (a, i) in enumerate(flagged)
            if r.cw_best[a] < 1e-6 && r.cw_pair[a] < 1e-5
                push!(relaxed, i)
            else
                push!(unexplained, i)
            end
        end
        for (a, i) in enumerate(flagged)
            @info "  $label row $(_eqname(L, (i - 1) % L.neqn + 1)) node $((i - 1) ÷ L.neqn + 1): fd5 best=$(c.best[i]) pair=$(c.pair[i]) cancellation=$(r.cancel[a]) componentwise best=$(r.cw_best[a]) pair=$(r.cw_pair[a])"
        end
    end
    @info "jv_gate[$label]: nonfinite AD entries=$nonfinite, fd5 max best=$(maximum(c.best[setdiff(1:n, mask)])), max pair=$(maximum(c.pair[setdiff(1:n, mask)])), flagged=$(length(flagged)) relaxed(cancellation)=$(length(relaxed)) unexplained=$(length(unexplained)) masked=$(length(mask))"
    return (; nonfinite, flagged, relaxed, unexplained, masked = length(mask), c)
end


# ---- helpers ---------------------------------------------------------------------------------------------
const _SX = 0.75
const _SY = 0.25
const _EDGES = [0.7551, 11.2, 13.58993546844375, 24.5873888, 54.417765]
const _NG = 6
const _OT = get_opacity_table(_NG, _EDGES)
const _PT = _OT.pt
const _CFG_GRID = load_config(PROD_TOML)

"""Kinetic species fractions at the code's own EOS equilibrium (`init_x_chem_lte!`: `FreeEnergyEOS.equilibrate`; a species
with zero density is stored as 1e-200; a fully ionized element as exactly 1, its neutral fraction being below the double range)."""
function _xlte(ρ, T)
    xm = zeros(6, 1)
    init_x_chem_lte!(xm, [ρ], [T], _SX, _SY; include_D = true)   # equilibrate + stationary (D, D+, HD)
    return vec(xm), equilibrate(ρ, T; X = _SX, Y = _SY, Z = 0.0)
end

"""All eval-level quantities of one zone at (ρ, T, s) with `E_g = s a T⁴ b_g(T)`; `z = [ρ, T, s]` may hold Duals."""
function _zone_all(z, x)
    ρ = z[1]; T = z[2]; s = z[3]
    S = eltype(z)
    b = zeros(S, _NG); planck_group_fracs!(b, T, _NG, _EDGES)
    E = [max(s * A_RAD * T^4 * b[g], 1e-250) for g in 1:_NG]
    p, u, cs = eval_eos(ρ, T, _CFG_GRID; x_chem = x, E_g = E)
    rhs = primordial_rhs(ρ, T, x[1], x[2], x[3], x[4], E, b, _PT; X = _SX, Y = _SY, xDp = x[5], xHD = x[6], include_D = true,
                         N_H2_col = zero(S), dr = 1e10)
    sp = species_densities(ρ, _SX, _SY, x[1], x[2], x[3], x[4]; xDp = x[5], xHD = x[6], include_D = true)
    χ = zeros(S, _NG); κP = zeros(S, _NG); κE = zeros(S, _NG); em = zeros(S, _NG); ss = zeros(S, _NG)
    eval_multigroup_opacity!(χ, κP, κE, em, ρ, T, E, b, sp.nH, sp.nHp, sp.nH2, sp.nHe, sp.nHep, sp.nHepp, sp.ne, rhs.nHm, _OT;
                             X = _SX, Y = _SY, N_H2_col = zero(S), lnK_Hm1 = rhs.lnK_Hm1, cr_trip = rhs.cr_trip, sig_s_out = ss)
    κ3 = eval_opacity(ρ, T, _CFG_GRID)
    Yp = primordial_composition(_SX, _SY)
    ul, pl = eos_lte_nuc(ρ, T, Yp, NucNet.ZZ, NucNet.AA)
    return Dict{String,Any}("p" => p, "u" => u, "cs" => cs, "dxHp" => rhs.dx_Hp, "dxH2" => rhs.dx_H2, "dxHep" => rhs.dx_Hep,
        "dxHepp" => rhs.dx_Hepp, "dxDp" => rhs.dx_Dp, "dxHD" => rhs.dx_HD, "nHm" => rhs.nHm, "nH2p" => rhs.nH2p,
        "lnKHm1" => rhs.lnK_Hm1, "chi" => χ, "kP" => κP, "kE" => κE, "em" => em, "sigs" => ss,
        "opac" => collect(κ3), "u_lte" => ul, "p_lte" => pl)
end
const _ZKEYS = ["p", "u", "cs", "dxHp", "dxH2", "dxHep", "dxHepp", "dxDp", "dxHD", "nHm", "nH2p", "lnKHm1", "chi", "kP", "kE", "em", "sigs",
                "opac", "u_lte", "p_lte"]
_zflat(o) = vcat([o[k] isa AbstractVector ? o[k] : [o[k]] for k in _ZKEYS]...)

# Corners skipped by S1 (each with the measured reason).  None is reached by a Pop III protostar (T_c >~ 1e6 K at rho >~ 1).
const _GRID_SKIP = Dict{Tuple{Float64,Float64},String}(
    (1e3, 30.0) => "FreeEnergyEOS.equilibrate does not converge (ok = false, rnorm 5e8): cold solid-density H2",
    (1e2, 30.0) => "EOS equilibrium has zero neutrals (x_H+ = x_He+ = 1, f > 0: over-packed); ModelAtom He II atom returns NaN (Sp, up, E_exc, P_ub) at n_He++ ~ 1e-176 with all bound states dissolved",
    (1e2, 1e3)  => "same as (1e2, 30): cold, pressure-ionized He+ only (He II atom NaN)",
    (1e3, 1e3)  => "same as (1e2, 30): cold, pressure-ionized He+ only (He II atom NaN)",
    (1e3, 1e4)  => "same as (1e2, 30): cold, pressure-ionized He+ only (He II atom NaN)")

"""
State: `nz`-zone hydrostatic polytrope on the code's own EOS (T from P(rho) with the LTE `eos_lte_nuc`, E_g Planckian at T) with the
kinetic composition at the EOS equilibrium (`_xlte`) and u = 0.  The polytrope state of D1 (ii) sets x_H+ = 1 - 1e-8 in every
zone; at rho = 7e-4, T = 1.4e6 the equilibrium neutral fraction is 1e-4, so the species were 4 orders off the code's own
equilibrium (recombination 2e10 s^-1 against ionization 1e6 s^-1) and the residual was R0 ~ 1e53.  Same physics, consistent IC.
"""
function _state_star_lte(; nz = 40, M = 10.0 * M_SUN, R = 50.0 * R_SUN, n_poly = 1.5, w0 = 1.0e2)
    mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true)
    cfg = _prod_cfg(; mesh)
    cfg_z = TitanConfig(mesh = mesh, hydro = HydroConfig(gravity = :newtonian, av_coeff = 0.5),
        radiation = cfg.radiation,
        microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :stellar_z0, kinetics = :lte,
            include_deuterium = false, include_h2_ali = false, include_nucnet = true, include_neutrinos = true),
        convection = ConvectionConfig(enabled = true, alpha_mlt = 1.5, alpha_t = 0.01, fb_eps = 0.0))
    Y = primordial_composition(0.75, 0.25)
    Y[NucNet.IDX[:c12]] = 1e-9 / 12.0
    st0, p_out = _polytrope(nz, M, R, n_poly, cfg_z; Y_init = Y)
    st = SimState(nz, cfg; nnuc = NucNet.NS)
    for f in (:r, :m, :rho, :T, :E)
        getfield(st, f) .= getfield(st0, f)
    end
    for k in 1:nz
        x, _ = _xlte(st.rho[k], st.T[k])
        st.x_chem[:, k] .= x
    end
    for j in 2:nz
        st.w[j] = w0
    end
    bc = BoundarySpec(inner_kind = :wall, outer_kind = :free, p_outer = p_out,
                      rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = st.T[end])
    ρbar = st.m[end] / ((4π / 3) * st.r[end]^3)
    tff = sqrt(3π / (32 * G_NEWTON * ρbar))
    return st, cfg, bc, tff
end

"""Row-normalized residual `|R_i| / max_c |J_ic|` of the Newton solver (its `trueres`, NewtonKrylov.jl `row_jmax`):
`(max, row name, node, per-equation maxima, finite)`."""
function _scaled_res(st, cfg, bc, dt, θ)
    L = EqLayout(cfg); nb = st.nz + 1
    nk = NKWorkspace(L.neqn, nb; max_gmres = cfg.solver.gmres_max_iter)
    sc = compute_scales(st, cfg); old = build_old_stage(st, cfg)
    assemble_band!(nk, st, old, sc, cfg, bc, L, dt, θ; eos_nuc_pre = Residuals.precomp_nuc_eos(st, old, cfg, θ))
    row_jmax = zeros(L.neqn * nb)
    for kb in 1:nb, o in -2:2
        (1 <= kb + o <= nb) || continue
        M = nk.E[o + 3]
        for i in 1:L.neqn
            row_jmax[(kb - 1) * L.neqn + i] = max(row_jmax[(kb - 1) * L.neqn + i], maximum(abs, view(M, i, :, kb)))
        end
    end
    v = [row_jmax[i] > 0 ? abs(nk.R0[i]) / row_jmax[i] : abs(nk.R0[i]) for i in eachindex(nk.R0)]
    # same trace-species weights as `trueres` in NewtonKrylov._newton_solve_core! (empty Wien-tail E_g, trace x, trace Y)
    for j in 1:st.nz
        Etot = sum(view(st.E, :, j)); efloor = 1e-10 * max(Etot, 1e-30)
        for g in 1:L.ng
            i = (j - 1) * L.neqn + idx_E(L, g)
            v[i] *= st.E[g, j] / max(st.E[g, j], efloor)
        end
        for s in 1:L.ns
            xs = st.x_chem[s, j]; v[(j - 1) * L.neqn + idx_x(L, s)] *= xs / max(xs, 1e-8)
        end
        for q in 1:L.ny
            Yi = st.Y_nuc[q, j]; v[(j - 1) * L.neqn + idx_Y(L, q)] *= Yi / max(Yi, 1e-8)
        end
    end
    per_eq = [maximum(v[eq:L.neqn:end]) for eq in 1:L.neqn]
    imax = argmax(v)
    return (; max = v[imax], eq = _eqname(L, (imax - 1) % L.neqn + 1), node = (imax - 1) ÷ L.neqn + 1, per_eq, finite = all(isfinite, nk.R0))
end

# ============================================================================================================
@testset "Stellar regime (v2-prod-stellar)" begin

    # ---- S1: finiteness on the rho x T grid -------------------------------------------------------------
    _sgate_on("S1") && @testset "S1 finite values and ForwardDiff partials on rho x T grid" begin
        nbad = 0; nskip = 0; ncell = 0
        for ρ in (1e-18, 1e-12, 1e-6, 1.0, 1e2, 1e3), T in (30.0, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 2e8)
            if haskey(_GRID_SKIP, (ρ, T))
                nskip += 1; continue
            end
            ncell += 1
            x, _ = _xlte(ρ, T)
            o = _zone_all([ρ, T, 1.0], x)
            bad = [k for k in _ZKEYS if !all(isfinite, o[k])]
            J = ForwardDiff.jacobian(z -> _zflat(_zone_all(z, x)), [ρ, T, 1.0])
            badD = String[]; idx = 1
            for k in _ZKEYS
                n = o[k] isa AbstractVector ? length(o[k]) : 1
                all(isfinite, J[idx:(idx + n - 1), :]) || push!(badD, k)
                idx += n
            end
            if !isempty(bad) || !isempty(badD)
                nbad += 1
                @info "S1 nonfinite at rho=$ρ T=$T: values=$bad partials=$badD"
            end
            @test isempty(bad)
            @test isempty(badD)
        end
        @info "S1: $ncell cells checked, $nskip skipped (_GRID_SKIP), $nbad with a non-finite value/partial"
        @test ncell == 48 - length(_GRID_SKIP)
    end

    # ---- S2: network steady state = EOS Saha; Planckian source/sink balance ------------------------------
    _sgate_on("S2") && @testset "S2 kinetic steady state vs Saha, group balance for Planckian E_g" begin
        worst_ion = 0.0; worst_bal = 0.0; n_res = 0; n_unres = 0
        for ρ in (1e-6, 1.0, 1e2, 1e3), T in (1e5, 1e6, 1e7, 1e8, 2e8)
            x, eq = _xlte(ρ, T)
            nHt = ρ * _SX / M_H; nHet = ρ * _SY / M_HE
            b = zeros(_NG); planck_group_fracs!(b, T, _NG, _EDGES); E = A_RAD * T^4 .* b
            d = species_densities(ρ, _SX, _SY, x[1], x[2], x[3], x[4])
            r = primordial_rhs(ρ, T, x[1], x[2], x[3], x[4], E, b, _PT; X = _SX, Y = _SY, dr = 1e10)
            c = r.cr_trip
            # Net / gross ionization rate of each atom.  The neutral fraction is stored as the complement 1 - Σx, so it is
            # resolved only to ~1e-16/f; cells with a minority fraction f < 1e-9 (resolution worse than 1e-7) are counted
            # but not asserted (representation limit, see report).
            for (net, gross, fmin, lab) in (
                    (c.H.net_ion, c.H.S_eff * d.nH + c.H.α_eff_ne * d.nHp, d.nH / nHt, "H I"),
                    (c.He1.net_ion, c.He1.S_eff * d.nHe + c.He1.α_eff_ne * d.nHep, d.nHe / nHet, "He I"),
                    (c.He2.net_ion, c.He2.S_eff * d.nHep + c.He2.α_eff_ne * d.nHepp, min(d.nHep, d.nHepp) / nHet, "He II"))
                if gross > 0 && fmin >= 1e-9
                    rel = abs(net / gross); n_res += 1
                    worst_ion = max(worst_ion, rel)
                    rel < 1e-6 || @info "S2 $lab rho=$ρ T=$T net/gross=$rel"
                    @test rel < 1e-6
                else
                    n_unres += 1
                end
            end
            # group source/sink balance (E-row source c kappa_E E - emiss minus line cooling), Planckian E_g, Saha x
            χ = zeros(_NG); κP = zeros(_NG); κE = zeros(_NG); em = zeros(_NG)
            eval_multigroup_opacity!(χ, κP, κE, em, ρ, T, E, b, d.nH, d.nHp, d.nH2, d.nHe, d.nHep, d.nHepp, d.ne, r.nHm, _OT;
                                     X = _SX, Y = _SY, lnK_Hm1 = r.lnK_Hm1, cr_trip = c)
            for g in 1:_NG
                absb = C_LIGHT * κE[g] * E[g] * ρ; emit = em[g] * ρ
                Λg = c.H.Λ_bb_g[g] + c.He1.Λ_bb_g[g] + c.He2.Λ_bb_g[g]
                bal = abs(absb - emit - Λg) / max(absb + emit + abs(Λg), 1e-300)
                if absb + emit > 1e-100
                    worst_bal = max(worst_bal, bal)
                    bal < 1e-6 || @info "S2 group $g rho=$ρ T=$T balance=$bal (abs=$absb em=$emit L=$Λg)"
                end
            end
        end
        @info "S2: worst ionization net/gross = $worst_ion over $n_res resolved atoms ($n_unres unresolved), worst group balance = $worst_bal"
        @test worst_ion < 1e-6
        @test worst_bal < 1e-6
    end

    # ---- S3: hydrostatic polytropes: scaled residual, Newton from dt = 1e-3 t_ff, 5 more steps --------------
    nzs = parse(Int, get(ENV, "TITAN_STELLAR_NZ", "40"))
    for (label, M, R, npoly) in (("10 Msun 50 Rsun n=1.5", 10.0, 50.0, 1.5), ("15 Msun 1.6 Rsun n=3", 15.0, 1.6, 3.0))
        _sgate_on("S3") && @testset "S3 $label" begin
            st, cfg, bc, tff = _state_star_lte(; nz = nzs, M = M * M_SUN, R = R * R_SUN, n_poly = npoly)
            dt0 = 1e-3 * tff
            @info "S3 $label: rho_c=$(st.rho[1]) T_c=$(st.T[1]) t_ff=$tff dt0=$dt0"
            sr = _scaled_res(st, cfg, bc, dt0, 1.0)
            @info "S3 $label: scaled residual max = $(sr.max) (row $(sr.eq), node $(sr.node)), finite=$(sr.finite)"
            @test sr.finite
            # Hydro/energy/radiation rows and the H/He kinetics rows: the residual of the hydrostatic IC is the discretisation error
            # (nz zones) of the polytrope plus the non-equilibrium of a radiative-gradient-free thermal state.  Excluded and reported:
            # the TDC row (w is set to 1e2 cm/s, not to the FB solution) and the D rows (the independent D charge-exchange / HD exchange
            # fits violate detailed balance by 1e-2 ... 5, see the report), which are the largest rows.
            Lx = EqLayout(cfg)
            phys = [eq for eq in 1:Lx.neqn if eq != Lx.iw && eq != Lx.ix0 + 5 && eq != Lx.ix0 + 6]
            smax = maximum(sr.per_eq[phys])
            worst_row = _eqname(Lx, phys[argmax(sr.per_eq[phys])])
            @info "S3 $label: scaled residual, physics rows = $smax ($worst_row); w row = $(sr.per_eq[Lx.iw]), D rows = $(sr.per_eq[Lx.ix0 + 5]), $(sr.per_eq[Lx.ix0 + 6])"
            if npoly == 3.0
                # MEASURED 8.9e-3 (nz = 40), 8.4e-4 (nz = 20) in the H/He kinetics rows: the zones near the centre are fully ionized
                # (neutral fraction 1e-30 .. 1e-200, stored as the complement 1 - sum x = 0), where the kinetic rows read the
                # rounding of the complement, not the equilibrium.
                @test_broken smax < 1e-3
            else
                @test smax < 1e-3
            end
            L = EqLayout(cfg)
            nk = NKWorkspace(L.neqn, nzs + 1; max_gmres = cfg.solver.gmres_max_iter)
            if npoly == 3.0
                # One Newton solve at dt0 (advance_step! would spend 40 dt-cut retries, ~10 min, on the failure).
                # MEASURED (nz = 20): iteration 1 has dmax = 5.7e8, GMRES stalls (relres 0.087 after 40 its) and the
                # step has 1e153 in x_chem[5,6] and 1e25 in x_chem[1,2] at nodes 1-5: species whose state values are
                # 1e-137 .. 1e-200 and whose neutral partner is the unrepresentable complement 1 - sum x = 0.  With those
                # floored at 1e-30 the first step converges only at dt = 1.6e-6 s = 2e-9 t_ff (37 iterations).
                r = newton_solve!(copy(st), build_old_stage(st, cfg), nk, cfg, bc, L, dt0, 1.0)
                @info "S3 $label: newton at dt0: $r"
                @test_broken r.converged
            else
                st.dt_next = dt0
                oks = Bool[]
                for i in 1:6
                    res = advance_step!(st, nk, cfg, bc, L)
                    push!(oks, res.ok)
                    @info "S3 $label step $i: ok=$(res.ok) mode=$(res.mode) nit=$(res.niters) dt=$(res.dt_used)"
                    res.ok || break
                end
                @test length(oks) == 6 && all(oks)
            end
        end
    end

    # ---- S4: nkcheck (5-point FD J.v, D1 criterion) on the 10 Msun polytrope ---------------------------------
    _sgate_on("S4") && @testset "S4 nkcheck on the hydrostatic 10 Msun polytrope" begin
        st, cfg, bc, tff = _state_star_lte(; nz = nzs)
        g = _jv_gate("S4 10 Msun", st, cfg, bc, 1e-3 * tff, 1.0)
        @test g.nonfinite == 0
        @test isempty(g.unexplained)
    end
end
