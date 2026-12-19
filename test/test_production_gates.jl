# Production-configuration gates (V2_PRODUCTION_PLAN item D1): standalone, `include`-able.
#   D1  nkcheck (FD J.v vs AD J.v on every row) on the FULL production config at 3 states
#   D2  restart bit-identity over >= 50 steps (HDF5 checkpoint, fresh state + fresh NKWorkspace)
#   D3  semismooth Newton on the exact Fischer-Burmeister w rows: converges without fallback, exact residual and complementarity satisfied
#   D4  TR-BDF2 temporal order = 2 on a smooth radiative-relaxation problem
# D2 runs the requested mesh and duration (TITAN_GATES_D2_NZ=6,
# TITAN_GATES_D2_STEPS=50 by default) plus a fixed active convection case.
# TITAN_GATES_ONLY=D1|D2|D3|D4 selects one gate.
using Test
using LinearAlgebra
using ForwardDiff
using Titan
using Titan.Constants
using Titan.Config
using Titan.State
using Titan.IO
using Titan.FreeEnergyEOS
using Titan.LteCache
using Titan.NucNet
using Titan.MeshMotion
using Titan.MultigroupRad
using Titan.PrimordialNet
using Titan.Residuals
using Titan.NewtonKrylov
using Titan.Trbdf2
using Titan.H2Levels

include(joinpath(@__DIR__, "..", "benchmarks", "abn02_popiii.jl"))
include(joinpath(@__DIR__, "_nkcheck_av.jl"))

isdefined(@__MODULE__, :two_stage!) || include("fixed_stages.jl")

const GATES_SCRATCH = get(ENV, "TITAN_GATES_SCRATCH",
                          isdir("/zpool") ? "/zpool/nvme/data/tabel_scratch/titan_popiii/v2prod/gates" :
                                            joinpath(tempdir(), "titan_v2prod_gates"))
const GATES_ONLY = get(ENV, "TITAN_GATES_ONLY", "")
_gate_on(name) = isempty(GATES_ONLY) || GATES_ONLY == name
_gate_on("D1") && include("_nkcheck_limiters.jl")
const PROD_TOML = joinpath(@__DIR__, "..", "configs", "popiii_default.toml")

"""Copy of a `@kwdef` config struct with fields replaced (robust to added fields)."""
_with(x::T; kw...) where {T} =
    T(; merge(NamedTuple{fieldnames(T)}(ntuple(i -> getfield(x, i), fieldcount(T))), NamedTuple(kw))...)

"""Production config (configs/popiii_default.toml) with the mesh replaced (all physics untouched)."""
function _prod_cfg(; mesh = nothing, solver = nothing)
    c = load_config(PROD_TOML)
    @assert c.radiation.ngroups == 6 && c.convection.enabled && c.microphysics.kinetics == :primordial_coupled
    @assert c.microphysics.include_deuterium && !c.microphysics.include_h2_ali &&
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

"""(i) ABN02 IC (data/abn02_red_fig2.csv, z = 19 halo) with the full production physics, `nsteps` accepted steps."""
function _state_abn02(; nz = 100, nsteps = 0)
    prob = build_abn02_state(; nz, include_dm = true, include_convection = true,
                             include_nucnet = true, include_neutrinos = true,
                             integrator = :trbdf2, dt_init = 2.0e6, newton_tol = 1.0e-6)
    st, cfg, bc = prob.st, prob.cfg, prob.bc
    L = EqLayout(cfg)
    nk = NKWorkspace(L.neqn, nz + 1; max_gmres = cfg.solver.gmres_max_iter)
    for _ in 1:nsteps
        @assert advance_step!(st, nk, cfg, bc, L).ok
    end
    return st, cfg, bc
end

"""
(ii) Hydrostatic 10 Msun, 50 Rsun, n = 1.5 (fully convective, protostar-like) polytrope (TDC `w > 0` active
(away from the (w, F) = (0, 0) Fischer-Burmeister corner), full production physics, fully ionized H/He.
"""
function _state_star(; nz = 100, w_core = 3.0e4, M = 10.0 * M_SUN, R = 50.0 * R_SUN, n_poly = 1.5)
    mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true)
    cfg = _prod_cfg(; mesh)
    # T(rho) inversion uses the ZAMS-test EOS settings; the state is then re-hosted in the production config.
    cfg_z = TitanConfig(mesh = mesh, hydro = HydroConfig(gravity = :newtonian),
        radiation = cfg.radiation,
        microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :stellar_z0, kinetics = :lte,
            include_deuterium = false, include_h2_ali = false, include_nucnet = true, include_neutrinos = true),
        convection = ConvectionConfig(enabled = true, alpha_mlt = 1.5, alpha_t = 0.01, fb_eps = 0.0))
    Y = primordial_composition(0.75, 0.25)
    Y[NucNet.IDX[:c12]] = 1e-9 / 12.0
    st0, p_out = _polytrope(nz, M, R, n_poly, cfg_z; Y_init = Y)
    st = SimState(nz, cfg; nnuc = NucNet.NS)
    # Y_nuc keeps the SimState primordial default: :primordial_coupled hard-errors for Z > 0 (plan item A1)
    for f in (:r, :m, :rho, :T, :E)
        getfield(st, f) .= getfield(st0, f)
    end
    # Kinetic composition at the EOS equilibrium (as test_stellar_regime `_state_star_lte`).  The former fixed x_H+ = 1 - 1e-8 (neutral
    # fraction 1e-8 where the equilibrium is 1e-4 at rho = 7e-4, T = 1.4e6) is a population-INVERTED state (net bound-free gain, kappa_P < 0
    # in group 4 at rho = 1.6e-4, T = 5.6e5): the VEF source (eta/4pi + sigma_S J)/(kappa_P + sigma_S) has no value there
    # (kappa_P + sigma_S = -0.095 cm^2/g) and the typed trial-failure error is raised, as designed.
    init_x_chem_lte!(st.x_chem, st.rho, st.T, cfg.microphysics.x_primordial, cfg.microphysics.y_primordial; include_D = true)
    st.x_chem[I_H2, :] .= 1e-14;  st.x_chem[I_HD, :] .= 1e-14     # trace molecules as before (their equilibrium is 1e-200: FD noise floor)
    for j in 2:nz   # smooth, non-zero (no exact-zero upwind kink) velocity and positive TDC w
        st.u[j] = 50.0 * (st.r[j] / st.r[end]) * (1.0 + 0.1 * sin(0.7 * j))
        st.w[j] = w_core * (1.0 - (j - 1) / nz) + 1.0e2
    end
    bc = BoundarySpec(inner_kind = :wall, outer_kind = :free, p_outer = p_out,
                      rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = st.T[end])
    return st, cfg, bc
end

"""
(iii) Partially ionized H/He front (Whalen+04-like set-up, 8e4 K central source, n_H ~ 1e4 cm^-3): analytic tanh
ionization profile, attenuated 6-group radiation field, full production physics.  Not a solved state; the
Jacobian check is state-independent.
"""
function _state_ionfront(; nz = 100)
    mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = false)
    cfg = _prod_cfg(; mesh)
    ng = cfg.radiation.ngroups
    st = SimState(nz, cfg; nnuc = NucNet.NS)
    R_in, R_out, r_f = 1.0e13, 5.0e14, 1.5e14
    st.r .= [R_in * (R_out / R_in)^((j - 1) / nz) for j in 1:(nz + 1)]
    st.rho .= 2.2e-20
    st.m[1] = 0.0
    bsrc = zeros(ng); planck_group_fracs!(bsrc, 8.0e4, ng, cfg.radiation.edges_ev)
    bcmb = zeros(ng); planck_group_fracs!(bcmb, cfg.radiation.t_cmb, ng, cfg.radiation.edges_ev)
    nH = st.rho[1] * cfg.microphysics.x_primordial / M_H
    Efun(g, r, xH) = A_RAD * 8.0e4^4 * bsrc[g] * 0.25 * (R_in / r)^2 *
                     exp(-(g >= 4 ? 6.3e-18 * nH * (1.0 - xH) * (r - R_in) : 0.0)) +
                     A_RAD * cfg.radiation.t_cmb^4 * bcmb[g]
    xHp(r) = clamp(0.5 * (1.0 - tanh((r - r_f) / (0.15 * r_f))), 1e-6, 1.0 - 1e-6)
    for k in 1:nz
        rc = sqrt(st.r[k] * st.r[k + 1])
        x = xHp(rc)
        st.T[k] = 500.0 + 9500.0 * x * (1.0 + 0.013 * sin(1.7 * k))
        st.m[k + 1] = st.m[k] + st.rho[k] * (4π / 3) * (st.r[k + 1]^3 - st.r[k]^3)
        st.x_chem[I_HP, k]   = x
        st.x_chem[I_H2, k]   = 1e-5 * (1.0 - x) + 1e-9
        st.x_chem[I_HEP, k]  = 0.5 * x + 1e-8
        st.x_chem[I_HEPP, k] = 0.3 * x * x + 1e-12
        st.x_chem[I_DP, k]   = x
        st.x_chem[I_HD, k]   = 1e-6 * (1.0 - x) + 1e-12
        for g in 1:ng
            st.E[g, k] = max(Efun(g, rc, x), 1.0e-35)   # same positive floor as the ABN02 IC (exact 0 is not a state)
        end
    end
    for j in 1:(nz + 1), g in 1:ng   # outward free-streaming-like flux, strictly causal: 0 < F < c E on both sides
        st.F[g, j] = 0.5 * C_LIGHT * min(st.E[g, max(j - 1, 1)], st.E[g, min(j, nz)])
    end
    for j in 2:nz
        st.u[j] = 2.0e5 * (1.0 + 0.3 * sin(0.9 * j)) * xHp(st.r[j])+ 1.0e3
        st.w[j] = 1.0e2 * (1.0 + 0.5 * cos(0.5 * j))
    end
    @assert all(T -> abs(T - 6000.0) > 1.0 && abs(T - 8000.0) > 1.0, st.T)  # published-fit switch temperatures
    bc = BoundarySpec(inner_kind = :wall, outer_kind = :wall, rad_inner = :incident, T_rad_inner = 8.0e4,
                      rad_outer = :cmb, T_rad_outer = cfg.radiation.t_cmb)
    return st, cfg, bc
end

# ---- nkcheck helpers -------------------------------------------------------------------------------------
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

"""Run nkcheck and print the per-equation rows that exceed 1e-6 (row, name, error)."""
function _nkgate(label, st, cfg, bc, dt, θ; fixed_dofs = Int[], eps_list = (1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9))
    L = EqLayout(cfg)
    t = @elapsed chk = nkcheck(st, build_old_stage(st, cfg), cfg, bc, dt, θ; fixed_dofs, eps_list)
    bad = [(eq, _eqname(L, eq), chk.per_eq_max[eq]) for eq in 1:L.neqn if chk.per_eq_max[eq] >= 1e-6]
    @info "nkcheck[$label] neqn=$(L.neqn) max_rel_err=$(chk.max_rel_err) (eq $(chk.worst_eq) = $(_eqname(L, chk.worst_eq)), node $(chk.worst_block)) two_dec_err=$(chk.two_dec_err) plateau_ok=$(chk.plateau_ok) ad_repeat_err=$(chk.ad_repeat_err) rows>=1e-6=$bad T_row_max=$(chk.per_eq_max[5]) w_row_max=$(L.iw > 0 ? chk.per_eq_max[L.iw] : NaN)  ($(round(t; digits = 1)) s)"
    return chk, bad
end

"""
Copy of `st` with a deterministic smooth relative perturbation (amplitude `amp`) of T, rho and every E_g, and the TDC
velocity moved off zero.  The ABN02 core is flat to ~1e-14 relative (T, rho, x_H+ differ by round-off only), i.e. the
monotone Bezier limiter of the variable Eddington factors (BezierVEF `_bzyp`, control-point clamp) sits within 1e-14 of its
switch, while every FD step is >= 1e-5: FD averages over the switch, AD returns the derivative of the local branch.
A 1e-3 relative jitter of T (or rho, or x; measured separately) moves the state off the switch and the unmodified
criterion then passes on all rows.
"""
function _jittered(st; amp = 1.0e-3, w = 1.0e3)
    s = copy(st)
    for k in 1:s.nz
        s.T[k]   *= 1 + amp * sin(0.37k + 0.2)
        s.rho[k] *= 1 + amp * cos(0.53k + 0.1)
        for g in 1:s.ngroups
            s.E[g, k] *= 1 + amp * sin(0.29k + g)
        end
    end
    s.w[2:s.nz] .= w
    # AV (proto AVTENSION = 0) is C0 but has a kink at dudr = 0.  The flat infall core is (nearly) homologous, u/r = const, i.e.
    # dudr = r̄ Δ(u/r)/Δr ~ 0 over a plateau of zones, and at the regular centre dudr_1 = -u_1/r_2 = 0 at u_1 = 0: the exact state
    # sits ON the kink (AD takes one side, FD averages).  Move the state to the smooth side: a deterministic 1e-3 relative jitter
    # of u (as for T, rho, E) and u_1 > 0.  nkcheck only evaluates the residual, so the wall condition is not needed.
    for j in 2:s.nz
        s.u[j] *= 1 + amp * sin(0.41j + 0.3)
    end
    s.u[1] = 0.1 * maximum(abs, s.u)
    return s
end

"""
Five-point (Richardson-extrapolated, O(eps^4)) FD check of J.v, row by row, with the same probe direction `v`, the same
row error `|AD - FD| / max(|AD|, |FD|, 1e-10 max_row|AD|, 1e-30)` and the same two-consecutive-eps plateau rule as
`nkcheck`; only the stencil differs.  The 3-point stencil of `nkcheck` has truncation error O(eps^2) f'''/f' and
round-off error eps_mach*|terms|/eps, so on stiff rows (terms ~1e19-1e21) it can have no eps with both below 1e-6
even when AD is exact; the 5-point stencil removes the truncation term and moves the best eps to ~1e-3..3e-4.
Returns per-row `best`/`pair` errors, the FD values `fd[row, eps]`, AD J.v, the probe direction and the layout.
"""
function _fd5_check(st, cfg, bc, dt, θ; eps_list = (1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5), phase = 0.0)
    L = EqLayout(cfg); nb = st.nz + 1; n = L.neqn * nb
    sc = compute_scales(st, cfg); old = build_old_stage(st, cfg)
    v = [0.7 * sin(1.3 * i + 0.5 + phase) + 0.3 * cos(0.7 * i + phase) for i in 1:n]; v ./= norm(v)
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
    return (; best, pair, fd, Jv, R0, v, L, per_eq_scale, errs)
end

# The positive weight map has log P(x) = x - 7x³/6 + 21x³|x|/8 + O(x⁵).
# The five-point estimate therefore has a cubic error in h even on
# otherwise smooth rows. Cancel it using only actual residual differences.
# Start at the widest D1 spacing (roundoff dominates at smaller steps)
# and double four times. Check the outermost displacement is below 1%.
_cancel_cubic(fine,coarse) = fine + (fine-coarse)/7

function _front_temperature(st,cfg,bc,phase)
    hs = ntuple(j -> ldexp(1e-2,j-1),5)
    c = _fd5_check(st,cfg,bc,1.e3,1.;eps_list=hs,phase)
    @test 2last(hs)*maximum(abs,c.v) < 0.01
    L = c.L
    errors = map(L.it:L.neqn:length(c.v)) do i
        a = c.Jv[i]
        e = map(1:length(hs)-1) do j
            f = _cancel_cubic(c.fd[i,j],c.fd[i,j+1])
            abs(a-f)/max(abs(a),abs(f),1e-10*c.per_eq_scale[L.it],1e-30)
        end
        (minimum(e),minimum(max.(e[1:end-1],e[2:end])))
    end
    best,pair = maximum(first,errors),maximum(last,errors)
    @info "D1 ionization front thermal rows, cubic error removed" phase best pair
    @test best < 2e-9 && pair < 1e-8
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
    wT = [i for i in setdiff(1:n, mask) if ((i - 1) % L.neqn + 1) in (5, L.iw)]
    wT_best = maximum(c.best[wT]); wT_pair = maximum(c.pair[wT])
    @info "jv_gate[$label] T/w rows (fd5): max best=$wT_best max pair=$wT_pair ($(length(wT)) rows)"
    @info "jv_gate[$label]: nonfinite AD entries=$nonfinite, fd5 max best=$(maximum(c.best[setdiff(1:n, mask)])), max pair=$(maximum(c.pair[setdiff(1:n, mask)])), flagged=$(length(flagged)) relaxed(cancellation)=$(length(relaxed)) unexplained=$(length(unexplained)) masked=$(length(mask))"
    return (; nonfinite, flagged, relaxed, unexplained, masked = length(mask), c, wT_best, wT_pair)
end

# ============================================================================================================
# TESTS
# ============================================================================================================

@testset "Production gates (V2_PRODUCTION_PLAN D1-D4)" begin


    # ========================================================================================================
    # D1. nkcheck on the FULL production configuration, 100 zones, three physically distinct states.
    #     Criterion = the one used by the existing nkcheck tests (test_section4_5_gates, test_phase3):
    #     ad_repeat_err == 0 (bit-identical AD), max_rel_err < 1e-6, and the two-decade plateau rule
    #     (plateau_ok: two_dec_err <= 1e-5).  Not loosened; where the 3-point nkcheck is FD-limited, the same thresholds are
    #     applied with the 5-point stencil (`_jv_gate`) and, for cancelling rows only, relative to the sum of the row's terms.
    # ========================================================================================================
    _gate_on("D1") && @testset "D1 nkcheck, production config (6 groups, TDC, coupled kinetics + D, analytic H2 cooling, NucNet, neutrinos)" begin
        # ---- (i) ABN02 IC advanced 2 accepted steps ----------------------------------------------------
        @testset "(i) ABN02 IC + 2 steps" begin
            st, cfg, bc = _state_abn02(nz = 100, nsteps = 2)
            L = EqLayout(cfg)
            @test L.neqn == 43 && st.nz == 100
            # u_1 is Dirichlet at the regular centre (and the only kink of the AV there: dudr_1 = -u_1/r_2 = 0 at u_1 = 0): the probe
            # direction does not perturb it, so dudr_1 stays 0 on both sides of the FD stencil.
            chk, bad = _nkgate("i ABN02", st, cfg, bc, st.dt_next, 1.0; fixed_dofs = [EqLayout(cfg).iu])
            @test chk.ad_repeat_err == 0.0

            # The exact state is NOT a point where the discrete residual is differentiable, in two places, and FD cannot
            # certify the rows that see them (measured; AD is exact, see the jittered state below):
            #  (1) TDC row.  The core has w = 0 exactly (or |w| <= 3e-14) and F_tdc(w = 0) = 0 to round-off, i.e. it sits on the
            #      exact Fischer-Burmeister corner (w, F) = (0, 0): phi(w, F) = w + F - sqrt(w^2 + F^2) is homogeneous of degree 1
            #      there.  AD returns the slope at the (round-off sized) point, FD (steps >= 1e-5 >> |w|, |F|) the slope of the
            #      homogeneous function in the probe direction; neither is "the" derivative (at exactly (0,0) AD's value delta_w +
            #      delta_F is not even the one-sided directional derivative delta_w + delta_F - |(delta_w, delta_F)|).  The corner is
            #      not smoothed (newton_solve! is a semismooth Newton method on it); its rows are masked explicitly and COUNTED:
            #      every w row at a node with |w| < 1e-12 cm/s (this includes rows with w = 0, F >> 0 that are smooth and pass).
            #  (2) Nearly flat profiles. The finite perturbations cross the van Leer
            # slope switch for E₁ pressure work and Bézier slope switches for F₂, F₄.
            # Keep the ordinary results in the log and check the selected branches
            # independently below. The jittered test still covers every ordinary row.
            sc_w = compute_scales(st, cfg; dt = st.dt_next)
            corner = [(j - 1) * L.neqn + L.iw for j in 2:st.nz if abs(st.w[j]) <= max(1e-12, 1e-9 * sc_w.s_w[j])]
            @info "(i) exact FB corner rows masked: $(length(corner)) of $(st.nz - 1) w rows"
            @test length(corner) > 0   # the count is reported above (61 of 99 here); it depends on the accepted-step path, so it is not pinned
            near_onset_w = [(j - 1) * L.neqn + L.iw for j in 2:st.nz
                            if (j - 1) * L.neqn + L.iw ∉ corner && abs(st.w[j]) <= 2e-5 * sc_w.s_w[j]]
            unmasked_w = [(j - 1) * L.neqn + L.iw for j in 2:st.nz
                          if (j - 1) * L.neqn + L.iw ∉ corner && abs(st.w[j]) > 2e-5 * sc_w.s_w[j]]
            # A small nonzero w can still be in the fourth-order truncation regime at 1e-4
            # (or crossed by ±2*3e-5*s_w when w <= 2e-5*s_w). Retain the original best-error
            # check on `unmasked_w` and verify 4th-order convergence down to 3e-7 on `near_onset_w`.
            standard = (1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5)
            for phase in (0.0, π/2)
                c5 = _fd5_check(st, cfg, bc, st.dt_next, 1.0;
                                eps_list=(standard..., 1e-5, 3e-6, 1e-6, 3e-7), phase)
                @test all(isfinite, c5.Jv)
                errors = c5.errs[unmasked_w, 1:(length(standard) + 3)]
                @test all(isfinite, errors)
                best = maximum(minimum(errors[:,1:length(standard)], dims=2))
                triple = maximum(minimum(maximum(@view errors[i,j:j+2]) for j in 1:size(errors,2)-2)
                                 for i in axes(errors,1))
                @info "(i) unmasked w rows (fd5)" phase best triple rows=length(unmasked_w)
                @test best < 1e-7
                @test triple < 2e-6
                if !isempty(near_onset_w)
                    err_near = c5.errs[near_onset_w, (length(standard) + 1):end]
                    @test all(isfinite, err_near)
                    @test maximum(minimum(err_near, dims=2)) < 1e-8
                end
            end
            limited = (idx_E(L,1),idx_F(L,2),idx_F(L,4))
            @test all(isfinite,chk.per_eq_max)
            other = setdiff(1:L.neqn,(L.iw,L.iu,limited...))
            @test all(chk.per_eq_max[eq] < 1e-6 for eq in other)
            # u rows of the EXACT state.  The flat infall core is homologous to round-off (u/r = const, dudr ~ 1e-26 with round-off
            # sign, div < 0), and the AV (proto AVTENSION = 0) is C0 but not C1 at dudr = 0, so the residual has no classical
            # derivative there and a FD gate on these rows cannot be exact.  Exact decomposition instead:
            #  (a) with cq2 = 0 (everything else production) every u row passes the 1e-6 gate: all non-AV terms at the exact state;
            h = cfg.hydro
            cfg0 = TitanConfig(mesh = cfg.mesh, hydro = HydroConfig(; (n => getfield(h, n) for n in fieldnames(HydroConfig))..., cq2 = 0.0),
                               radiation = cfg.radiation, microphysics = cfg.microphysics, convection = cfg.convection,
                               solver = cfg.solver, output = cfg.output)
            chk0, _ = _nkgate("i ABN02, cq2 = 0", st, cfg0, bc, st.dt_next, 1.0; fixed_dofs = [L.iu])
            @test chk0.per_eq_max[L.iu] < 1e-6
            #  (b) production AV, u rows.  The AV is C0 at its active-set switch (div<0 && dudr<0), so the FD ladder of nkcheck is only
            #      exact in zones whose indicator is the same at the base state and at EVERY state the ladder evaluates (all steps,
            #      both signs, for the probe used).  Those "invariant" zones are computed directly from the ladder's residual
            #      evaluations (test-only hook Residuals.AV_ACTIVE_LOG).  u rows with both adjacent zones invariant: the 1e-6 gate with
            #      production AV, no guard.  Remaining u rows: AD J·v vs the FD J·v with the indicator FROZEN to its base-state value
            #      (test-only hook Residuals.AV_FREEZE, `frozen` kwarg of av_stress; Float64 evaluations only), same 1e-6 criterion.
            #  (c) the AV Jacobian itself is also gated by the jittered state below and by test_av_tensor.
            let r = nkcheck_av_sets(st, cfg, bc, st.dt_next, 1.0; fixed_dofs = [L.iu]), setA = r.setA, setB = r.setB, eA = r.eA, eB = r.eB
                bad = sort!([(j, e) for (j, e) in vcat(collect(zip(setA, eA)), collect(zip(setB, eB))) if e >= 1e-6])
                @info "(i) u rows, production AV, u_1 fixed: invariant set A = $(length(setA)) rows (worst $(maximum(eA, init = 0.0)) at node $(isempty(setA) ? 0 : setA[argmax(eA)])), " *
                      "variant set B = $(length(setB)) rows, frozen-indicator J·v (worst $(maximum(eB, init = 0.0)) at node $(isempty(setB) ? 0 : setB[argmax(eB)])); " *
                      "ladder evaluations = $(r.nladder); nodes > 1e-6: $bad"
                @test !isempty(setA)
                @test all(e < 1e-6 for e in eA)
                @test all(e < 1e-6 for e in eB)
                # outer-node u row (nz + 1): not in A or B (those cover nodes 2..nz); plain nkcheck row error at the exact state
                @info "(i) outer-node u row (nz+1) error at the exact state: $(r.edge[2])"
                @test r.edge[2] < 1e-6
            end
            @test chk.per_eq_max[idx_F(L,2)] < 1e-3
            D1Limiters.check_stationary()
            for phase in (0.,π/2)
                D1Limiters.check(st,cfg,bc,phase)
            end

            # Same state moved off the corner and off the limiter switch (deterministic 1e-3 relative jitter of T, rho, E_g;
            # w = 1e3 cm/s): the UNMODIFIED nkcheck criterion on all 43 x 101 rows.
            stj = _jittered(st)
            chkj, _ = _nkgate("i ABN02, jittered + w=1e3", stj, cfg, bc, st.dt_next, 1.0)
            @test chkj.ad_repeat_err == 0.0
            @test chkj.max_rel_err < 1e-6
            @test chkj.plateau_ok
            @test all(chkj.per_eq_max[eq] < 1e-6 for eq in 1:L.neqn)
            @test chkj.per_eq_max[5] < 1e-7 && chkj.per_eq_max[L.iw] < 1e-9      # T, w rows, 3-point
        end

        # ---- (ii) hydrostatic convective protostar, TDC w > 0 -------------------------------------------
        @testset "(ii) hydrostatic convective protostar (w > 0)" begin
            st, cfg, bc = _state_star(nz = 100)
            L = EqLayout(cfg)
            @test minimum(st.w[2:st.nz]) > 0.0
            # The ladder gets an extra 1e-2 rung (case (ii) only).  Measured error vs eps of row x_chem[2] (H2), node 87:
            #   eps   1e-1    1e-2    1e-3    1e-4    1e-5    1e-6
            #   err   5.3e-4  5.1e-6  5.8e-7  1.3e-5  8.6e-5  1.9e-3
            # (prop. eps^2 above the minimum = FD truncation, prop. 1/eps below = residual round-off; no floor).  The minimum lies
            # between 1e-3 and 1e-4, so the default ladder (starting at 1e-3) had no two-consecutive-decade window below
            # plateau_tol = 1e-5 (two_dec_err 1.32e-5); the window (1e-2, 1e-3) holds it.  plateau_tol and the 1e-6 gate are unchanged.
            chk, bad = _nkgate("ii star", st, cfg, bc, 1.0e2, 1.0; eps_list = (1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9))
            @test chk.ad_repeat_err == 0.0
            # The response Jacobian J_resp of the zone EOS + model atom is differentiated once more (TDC thermodynamics
            # th = lresp(d_lr, omega)) EXACTLY: the nested-ForwardDiff Hessian of J_resp (LinearResponse.lresp_eval_lifted; the
            # model atom's IFT solve and the metal-field IFT are generic over nested Duals).  The outer interface row
            # (w, node nz) was 1.5e-6 with the former finite-difference lift at h = 1e-6, 2.7e-7 at 1e-5, and is 1.5e-7 now
            # (the remainder is the 3-point FD floor of the residual).
            @test chk.max_rel_err < 1e-6
            @test chk.plateau_ok
            @test all(chk.per_eq_max[eq] < 1e-6 for eq in 1:L.neqn)
            @test chk.per_eq_max[L.iw] < 3e-7 && chk.per_eq_max[5] < 3e-7      # w, T rows (measured 2.3e-9, 2.6e-7 with live BBN p(d,γ)³He burning)
        end

        # ---- (iii) ionization front, partially ionized H/He zones ---------------------------------------
        @testset "(iii) ionization front (partially ionized H, He)" begin
            st, cfg, bc = _state_ionfront(nz = 100)
            @test count(x -> 0.05 < x < 0.95, st.x_chem[I_HP, :]) >= 5
            chk, bad = _nkgate("iii ionfront", st, cfg, bc, 1.0e3, 1.0)
            @test chk.ad_repeat_err == 0.0
            # Cold neutral outer slab: zone 100 has Gamma_1 < 0 (and c_P, delta < 0) so the sound speed
            # cs = sqrt(max(Gamma_1 P / rho, 0)) is exactly 0 with a 0 * Inf = NaN partial under AD (51 non-finite J.v
            # entries in rows x_chem, Y_nuc, w at nodes 99, 100 through the turbulent diffusivity).  Residuals._sqrt_nn gives
            # the (exact) zero derivative of max(.,0) there.  `nkcheck` skips NaN rows silently, so finiteness is asserted here.
            g = _jv_gate("iii ionfront", st, cfg, bc, 1.0e3, 1.0)
            @test g.nonfinite == 0
            @test isempty(g.unexplained)
            @test g.wT_best < 1e-8 && g.wT_pair < 1e-8            # T, w rows, 5-point (measured 1.5e-9, 2.5e-9)
            # The fixed 0ae9a0a7 control needed componentwise checks at these
            # four rows. Correctly resolved rows may leave this set. A new
            # cancellation site must be investigated even if the count falls.
            L = g.c.L
            row(k,eq) = (k-1)*L.neqn + eq
            known = (row(12,L.ix0+I_HP),row(14,L.ix0+I_HP),row(20,L.ix0+I_DP),row(36,L.iu))
            @test all(isfinite,g.c.errs) && all(i -> i in known,g.relaxed)
            cfg_nc = _with(cfg; convection = _with(cfg.convection; enabled = false))
            chk_nc, _ = _nkgate("iii ionfront, convection off", st, cfg_nc, bc, 1.0e3, 1.0)
            @test chk_nc.ad_repeat_err == 0.0
            g_nc = _jv_gate("iii ionfront, convection off", st, cfg_nc, bc, 1.0e3, 1.0)
            @test g_nc.nonfinite == 0
            @test g_nc.wT_pair < 1e-8
            @test _cancel_cubic(2.0+0.125,2.0+1.0) == 2.0
            for phase in (0.,π/2,π/4,-π/4)
                _front_temperature(st,cfg_nc,bc,phase)
            end
            @test isempty(g_nc.flagged)   # plain 5-point criterion, no relaxation, with convection off
        end
    end

    # ========================================================================================================
    # D1e. Residual failure on a Newton trial state is a non-finite value, not an exception (plan rule 6).
    #      `Residuals._log_nn` replaces `log` of the zone pressure / density ratios in the TDC interface block:
    #      identical for x >= 0, NaN (value AND partials) for x < 0 instead of DomainError.  `newton_solve!`'s line
    #      search (NewtonKrylov.jl: `if all(isfinite, nk.R_try)`; otherwise alpha *= 0.5, ... `accepted = false`) treats a
    #      non-finite residual as a failed trial.  `Residuals._sqrt_nn` is the finite-derivative sqrt(max(x, 0)).
    # ========================================================================================================
    _gate_on("D1") && @testset "D1e non-throwing residual guards" begin
        lg = Titan.Residuals._log_nn; sq = Titan.Residuals._sqrt_nn
        @test lg(2.5) === log(2.5) && lg(0.0) === log(0.0)
        @test isnan(lg(-1.0))
        d = lg(ForwardDiff.Dual(-1.0, 1.0))
        @test isnan(ForwardDiff.value(d)) && isnan(ForwardDiff.partials(d)[1])
        d = lg(ForwardDiff.Dual(2.0, 1.0))
        @test ForwardDiff.value(d) === log(2.0) && ForwardDiff.partials(d)[1] === 0.5
        for x in (4.0, 0.0, -3.0)
            @test sq(x) === sqrt(max(x, 0.0))
        end
        @test ForwardDiff.partials(sq(ForwardDiff.Dual(-3.0, 1.0)))[1] === 0.0   # was 0 * Inf = NaN
        @test ForwardDiff.partials(sq(ForwardDiff.Dual(4.0, 1.0)))[1] === 0.25
    end

    # ========================================================================================================
    # D2. Restart bit-identity: N continuous steps vs (N/2 steps -> HDF5 checkpoint -> fresh state + fresh
    #     NKWorkspace -> N/2 steps).  Full production physics (nh2lev = 0, see below).  The continuous run is
    #     checkpointed at step N/2 (writing a checkpoint does not touch the state), so the two runs share the
    #     first N/2 steps.  Every array is compared bitwise (UInt64 reinterpretation), plus dt history.
    # ========================================================================================================
    # With the first-law parcel response all five interior faces of the
    # six-zone cloud are stable. D3's 24-zone grid has moving eddies at
    # steps 25 and 26, but they can decay to zero before step 50. Require
    # activity across this particular checkpoint and compare every resumed
    # velocity, including the return to the active constraint w = 0.
    active_case = (24, 50)
    cases = Tuple{Int,Int}[]
    if _gate_on("D2")
        requested = (parse(Int, get(ENV, "TITAN_GATES_D2_NZ", "6")),
                     parse(Int, get(ENV, "TITAN_GATES_D2_STEPS", "50")))
        push!(cases, requested)
        requested == active_case || push!(cases, active_case)
    end
    @testset "D2 restart bit-identity (zones, steps) = $fixture" for fixture in cases
        nz, N = fixture
        @test N >= 50 && iseven(N)
        st0, cfg, bc = _state_abn02(nz = nz, nsteps = 0)
        @test !cfg.microphysics.include_h2_ali
        stA = st0
        @test stA.nh2lev == 0
        L = EqLayout(cfg)
        nkA = NKWorkspace(L.neqn, nz + 1; max_gmres = cfg.solver.gmres_max_iter)
        x_0 = copy(stA.x_chem)
        w_history = Vector{Float64}[]
        dts = Float64[]; modes = Symbol[]
        bits(a) = reinterpret(UInt64, vec(a))
        mkpath(GATES_SCRATCH)
        mktempdir(GATES_SCRATCH) do dir
            ck = joinpath(dir, "ck_half.h5")
            for i in 1:N
                r = advance_step!(stA, nkA, cfg, bc, L)
                @test r.ok
                r.ok || break
                push!(dts, r.dt_used); push!(modes, r.mode)
                i >= N ÷ 2 && push!(w_history, copy(stA.w))
                i == N ÷ 2 && save_checkpoint(ck, stA, cfg)
            end
            stB, cfgB = load_checkpoint(ck)
            @test cfgB == cfg
            @test stB.step == N ÷ 2
            @test bits(stB.w) == bits(first(w_history))
            nkB = NKWorkspace(L.neqn, nz + 1; max_gmres = cfgB.solver.gmres_max_iter)
            dtsB = Float64[]
            for i in (N ÷ 2 + 1):N
                r = advance_step!(stB, nkB, cfgB, bc, L)
                @test r.ok
                r.ok || break
                push!(dtsB, r.dt_used)
                @test bits(stB.w) == bits(w_history[i - N ÷ 2 + 1])
            end
            @test dtsB == dts[(N ÷ 2 + 1):N]                         # dt history bit-identical
            @test stB.step == stA.step == N
            @test reinterpret(UInt64, stA.time) == reinterpret(UInt64, stB.time)
            @test reinterpret(UInt64, stA.dt) == reinterpret(UInt64, stB.dt)
            @test reinterpret(UInt64, stA.dt_next) == reinterpret(UInt64, stB.dt_next)
            for f in (:r, :m, :u, :F, :w, :rho, :T, :E, :x_chem, :Y_nuc)
                @test bits(getfield(stA, f)) == bits(getfield(stB, f))
            end
            for f in fieldnames(typeof(stA.ctrl))
                @test getfield(stA.ctrl, f) === getfield(stB.ctrl, f)
            end
            @test isequal(stA, stB)
        end
        # the run really evolved the quantities the checkpoint must carry
        @test maximum(abs.(stA.x_chem .- x_0)) > 1e-8
        if fixture == active_case
            @test maximum(w_history[1]) > 0
            @test maximum(w_history[2]) > 0
            @test w_history[1] != w_history[2]
        end
        counts = Dict(m => count(==(m), modes) for m in unique(modes))
        @info "D2: nz=$nz N=$N modes=$counts t_end=$(stA.time) s" w_checkpoint=maximum(w_history[1]) w_next=maximum(w_history[2])
    end

    # ====================================================================================================
    # D3. Semismooth Newton on the exact Fischer-Burmeister w rows (fb_eps = 0; no smoothing, no continuation).
    #     States: ABN02 IC + n steps, production physics, TDC w > 0 in some zones and w = 0 corner zones elsewhere,
    #     i.e. the complementarity rows are genuinely active.  No stored reference: the gate asserts properties of
    #     the single exact solve itself on three cases (nz24/3 steps, nz24/8 steps, nz40/5 steps):
    #       (1) converges, no fallback (newton_solve! IS the single exact solve);
    #       (2) the converged state satisfies the exact (eps = 0) residual: a re-solve converges in one iteration and
    #           its scaled-norm residual (max_r |R_r| / max_c |J_rc|) is <= max(10 tol, 1e-8);
    #       (3) Newton iterations <= 8 (measured 5 on every case; the old continuation path took 31-44);
    #       (4) complementarity at convergence, from the exact FB row phi(w, F) evaluated at the solution:
    #           w >= -tol_w (tol_w = 10 tol max(w), reported), and the FB row |phi| is at tolerance (phi = 0 with
    #           w >= 0 is equivalent to min(w, F) = 0, F >= 0).
    # ====================================================================================================
    _gate_on("D3") && @testset "D3 semismooth exact-FB solve: no fallback, exact residual, complementarity" begin
        for (nz, ns) in ((24, 3), (24, 8), (40, 5))
            st_n, cfg, bc = _state_abn02(nz = nz, nsteps = ns)
            @test cfg.convection.fb_eps == 0.0 && cfg.convection.enabled
            @test count(>(1e-30), st_n.w) >= 1   # at least one zone with the TDC unknown active
            L = EqLayout(cfg)
            nk = NKWorkspace(L.neqn, st_n.nz + 1; max_gmres = cfg.solver.gmres_max_iter)
            dt = st_n.dt_next
            old = build_old_stage(st_n, cfg)
            tol = cfg.solver.newton_tol

            st_s = copy(st_n); @. st_s.r = st_n.r + st_n.u * dt
            rs = newton_solve!(st_s, old, nk, cfg, bc, L, dt, 1.0)
            @test rs.converged                                  # (1)
            @test rs.niters <= 8                                # (3)
            @info "D3 nz=$nz steps=$ns: niters=$(rs.niters) trueres=$(rs.trueres) (tol=$tol)"

            # (2) the iterate satisfies the EXACT residual
            st_chk = copy(st_s)
            rx = newton_solve!(st_chk, old, nk, cfg, bc, L, dt, 1.0)
            @test rx.converged && rx.niters == 1
            @test rx.trueres <= max(10.0 * tol, 1.0e-8)

            # (4) complementarity from the exact FB row at the solution
            sc = compute_scales(st_s, cfg)
            Rv = zeros(Float64, nk.n)
            residual!(Rv, zeros(Float64, nk.n), st_s, old, sc, cfg, bc, L, dt, 1.0)
            phi = [Rv[(j - 1) * L.neqn + L.iw] for j in 1:(st_s.nz + 1)]
            wmax = max(maximum(st_s.w), 1.0)
            tol_w = 10 * tol * wmax
            wmin = minimum(st_s.w)
            nact = count(>(1e-30), st_s.w)
            @info "D3 nz=$nz steps=$ns: most-negative w=$wmin (tol_w=$tol_w), w>0 zones=$nact, max|phi|=$(maximum(abs, phi)), max|phi| over w>0 zones=$(maximum(abs, phi[st_s.w .> 1e-30]; init = 0.0))"
            @test wmin >= -tol_w
            @test nact >= 1
            @test all(abs.(phi) .<= tol_w)
        end
    end

    # ========================================================================================================
    # D4. TR-BDF2 temporal order = 2.  Smooth problem: spatially uniform non-equilibrium gas/radiation thermal
    #     relaxation (ideal gas, grey radiation, constant opacity). Prescribe the step for the
    #     convergence sequence using the stage harness. Also test the adaptive driver on the
    #     initial state at every resolution. It must reject excessive curvature at the floor.
    #     Error vs a dt/16 reference at fixed t_end; observed order from successive halvings.
    # ========================================================================================================
    _gate_on("D4") && include("test_tdc_time.jl")
    _gate_on("D4") && @testset "D4 TR-BDF2 observed order = 2.0 +- 0.2 (radiative relaxation, dt, dt/2, dt/4 vs dt/16)" begin
        ρ₀, κ, T₀, Trad = 1e-8, 0.4, 2e4, 1e4
        γ = 5.0 / 3.0
        τ = 1/(C_LIGHT*ρ₀*κ)
        capacity = ρ₀*K_BOLTZ/(M_H*(γ-1))
        E₀ = A_RAD*Trad^4
        total = capacity*T₀ + E₀
        # Uniform closed slab: the only dynamics are local thermal
        # exchange. Integrate the independent scalar equation in t/τ
        # by RK4 and verify refinement against the nonlinear solve scale.
        temp(E) = (total-E)/capacity
        rhs(E) = A_RAD*temp(E)^4 - E
        function independent(n)
            h = 1/n
            E = E₀
            for _ in 1:n
                a = rhs(E)
                b = rhs(E+h*a/2)
                c = rhs(E+h*b/2)
                d = rhs(E+h*c)
                E += h*(a+2b+2c+d)/6
            end
            (;E,T=temp(E))
        end
        function relax(nsteps,t_end)
            dt = t_end / nsteps
            cfg = TitanConfig(
                mesh = MeshConfig(geometry = :planar, mode = :eulerian, regular_centre = false),
                hydro = HydroConfig(gravity = :none),
                radiation = RadiationConfig(enabled = true, ngroups = 1, edges_ev = Float64[]),
                microphysics = MicrophysicsConfig(eos = :ideal, gamma_ideal = γ, mu_ideal = 1.0,
                    opacity = :constant, kappa_const = κ, kinetics = :none, include_deuterium = false,
                    include_h2_ali = false, include_nucnet = false, include_neutrinos = false),
                convection = ConvectionConfig(enabled = false),
                solver = SolverConfig(integrator = :trbdf2, dt_init = dt, dt_min = dt, dt_max = dt,
                                      newton_tol = 1e-12, newton_max_iter = 40, max_retries = 1))
            nz = 3
            st = SimState(nz, cfg)
            st.r .= collect(range(0.0, 1.0e8; length = nz + 1))
            st.rho .= ρ₀; st.T .= T₀
            st.m .= [0.0; cumsum(st.rho .* diff(st.r))]
            st.E .= E₀
            st.dt_next = dt
            bc = BoundarySpec(inner_kind = :wall, outer_kind = :wall, rad_inner = :reflect, rad_outer = :reflect)
            L = EqLayout(cfg)
            nk = NKWorkspace(L.neqn, nz + 1; max_gmres = 40)
            trial = copy(st)
            first = advance_step!(trial, NKWorkspace(L.neqn,nz+1), cfg, bc, L)
            for i in 1:nsteps
                r = two_stage!(st, nk, cfg, bc, L, dt)
                r.ok || error("D4 failed at $(r.why), step $i of $nsteps")
                if i == 1
                    err = estimate_error(r.st_n,r.st_g,st,cfg;dt)
                    @info "D4 first step" dt err first.mode
                    if err > Trbdf2.TRBDF2_ACCEPT_LIMIT
                        @test !first.ok && first.mode == :error_floor
                        @test trial.time == 0 && trial.ctrl.n_reject_err == 1
                    else
                        @test first.ok && first.mode == :trbdf2 && first.dt_used == dt
                        @test trial.T ≈ st.T && trial.E ≈ st.E
                    end
                end
            end
            # Closed reflecting walls preserve spatial uniformity. Allow
            # a nonlinear-solve tolerance per step for accumulated errors.
            tol = nsteps*cfg.solver.newton_tol
            @test maximum(abs.(st.T ./ st.T[2] .- 1)) <= tol
            @test maximum(abs.(st.E ./ st.E[1,2] .- 1)) <= tol
            @test maximum(abs.((capacity .* st.T .+ vec(st.E)) ./ total .- 1)) <= tol
            @test isapprox(st.time,t_end;rtol=1e-12)
            return (;T = st.T[2], E = st.E[1, 2], tol)
        end
        N0 = 16
        # Retain all four original meshes at 0.4 s. After 48 absorption
        # times the physical disequilibrium is below roundoff.
        for n in N0 .* (1,2,4,16)
            y = relax(n,0.4)
            @test abs(A_RAD*y.T^4/y.E - 1) <= y.tol
        end
        # Measure truncation error while the transient is still resolved.
        runs = [relax(n,τ) for n in N0 .* (1,2,4,16)]
        exact = independent(1024)
        err(y,r) = max(abs(y.T - r.T) / r.T, abs(y.E - r.E) / r.E)
        @test err(independent(512),exact) < 1e-12
        for ref in (last(runs),exact)
            e = [err(y,ref) for y in runs[1:3]]
            p = [log2(e[1] / e[2]), log2(e[2] / e[3])]
            @info "D4 at one absorption time, errors=$e, observed order=$p" τ ref
            @test e[3] > 1e-9
            @test all(1.8 <= q <= 2.2 for q in p)
        end
    end
end
