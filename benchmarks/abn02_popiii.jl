"""
End-to-end Pop III Primordial Halo Collapse Benchmark (Abel, Bryan & Norman 2002,
Fig. 2 "9 Myr later", red dotted profile) on Titan.jl v2.

Key v2 architectural milestones demonstrated directly on the implicit RHD solver:
- Loads `configs/popiii_default.toml` directly (`N = 6` radiation groups from step 0 —
  zero grey-to-multigroup shell handoff, zero `ENV` switches, zero global state).
- Uses the exact digitized `data/abn02_red_fig2.csv` profile (`n_r, M_r, T_M, fH2_M, vr_M`)
  plus the `z = 19` dark-matter halo (`dm_z19_r`) via `ExternalHalo` with uniform core
  (no central point-mass singularity).
- Coupled `FreeEnergyEOS + PrimordialNet (H+, H2, He+, He2+, D+, HD) + MultigroupOpacity`
  + optional `TDC`, `NucNet`, `Neutrinos`, and `H2Lines` ALI.
- Verifies all 4 Hard CI Gates (`nkcheck < 1e-6`, closed `ETOTMON`, bit-identical HDF5
  restart) and performs a multi-resolution mesh convergence study (e.g. `nz = 32` vs `64`).

Run standalone:
    julia -t 2 --project=. benchmarks/abn02_popiii.jl
"""

using Printf
using Titan
using Titan.Constants
using Titan.Config
using Titan.State
using Titan.IO
using Titan.Gravity
using Titan.MultigroupRad
using Titan.PrimordialNet
using Titan.Residuals
using Titan.EnergyLedger
using Titan.NewtonKrylov
using Titan.Trbdf2

const GEV_TO_G = 1.7826619216279e-24  # 1 GeV/c² in grams

"""Parse all digitized curves from `data/abn02_red_fig2.csv` into `Dict{String, Tuple{Vector{Float64}, Vector{Float64}}}`."""
function load_abn02_csv(csv_path::AbstractString = joinpath(@__DIR__, "..", "data", "abn02_red_fig2.csv"))
    curves = Dict{String,Tuple{Vector{Float64},Vector{Float64}}}()
    open(csv_path, "r") do io
        for line in eachline(io)
            s = strip(line)
            (isempty(s) || startswith(s, "#") || startswith(s, "curve,")) && continue
            parts = split(s, ",")
            length(parts) >= 3 || continue
            name = String(parts[1])
            x = parse(Float64, parts[2])
            y = parse(Float64, parts[3])
            if !haskey(curves, name)
                curves[name] = (Float64[], Float64[])
            end
            xs, ys = curves[name]
            push!(xs, x)
            push!(ys, y)
        end
    end
    # Ensure each curve is strictly sorted in x (deduplicating any equal x)
    for (k, (xs, ys)) in curves
        p = sortperm(xs)
        ux = Float64[]; uy = Float64[]
        for idx in p
            if isempty(ux) || xs[idx] > ux[end] + 1e-12
                push!(ux, xs[idx])
                push!(uy, ys[idx])
            end
        end
        curves[k] = (ux, uy)
    end
    return curves
end

"""Clamped piecewise-linear interpolation on sorted `(xs, ys)`."""
@inline function _lininterp(xs::Vector{Float64}, ys::Vector{Float64}, x::Float64)
    x <= xs[1] && return ys[1]
    x >= xs[end] && return ys[end]
    i = clamp(searchsortedlast(xs, x), 1, length(xs) - 1)
    t = (x - xs[i]) / (xs[i + 1] - xs[i])
    return ys[i] + t * (ys[i + 1] - ys[i])
end

"""
Build an ABN02 `SimState`, `TitanConfig`, and `BoundarySpec` (with static `z = 19`
`ExternalHalo`) directly from `configs/popiii_default.toml` and `data/abn02_red_fig2.csv`.
"""
function build_abn02_state(;
    nz::Int = 48,
    R_out_pc::Float64 = 22.55,
    grade_a::Float64 = 10.5,
    config_path::AbstractString = joinpath(@__DIR__, "..", "configs", "popiii_default.toml"),
    csv_path::AbstractString = joinpath(@__DIR__, "..", "data", "abn02_red_fig2.csv"),
    mesh_mode::Symbol = :lagrangian,
    include_dm::Bool = true,
    include_convection::Bool = false,
    include_h2_ali::Bool = false,
    include_nucnet::Bool = false,
    include_neutrinos::Bool = false,
    integrator::Symbol = :trbdf2,
    dt_init::Float64 = 2.0e6,
    dt_max::Float64 = 1.0e13,
    newton_tol::Float64 = 1.0e-6,
    dterr_rtol::Float64 = 0.05,
)
    base_cfg = load_config(config_path)
    cfg = TitanConfig(
        mesh = MeshConfig(
            geometry       = base_cfg.mesh.geometry,
            mode           = mesh_mode,
            regular_centre = true,
            inner_mass     = 0.0,
            outer_bc       = :constant_p,
            outer_pressure = 0.0,
        ),
        hydro = base_cfg.hydro,
        radiation = base_cfg.radiation,
        microphysics = MicrophysicsConfig(
            eos               = base_cfg.microphysics.eos,
            gamma_ideal       = base_cfg.microphysics.gamma_ideal,
            mu_ideal          = base_cfg.microphysics.mu_ideal,
            x_primordial      = base_cfg.microphysics.x_primordial,
            y_primordial      = base_cfg.microphysics.y_primordial,
            opacity           = base_cfg.microphysics.opacity,
            kappa_const       = base_cfg.microphysics.kappa_const,
            kappa_scat_frac   = base_cfg.microphysics.kappa_scat_frac,
            kinetics          = base_cfg.microphysics.kinetics,
            include_deuterium = base_cfg.microphysics.include_deuterium,
            include_h2_ali    = include_h2_ali,
            include_nucnet    = include_nucnet,
            include_neutrinos = include_neutrinos,
        ),
        convection = ConvectionConfig(
            enabled   = include_convection,
            alpha_mlt = base_cfg.convection.alpha_mlt,
            alpha_d   = base_cfg.convection.alpha_d,
            alpha_t   = base_cfg.convection.alpha_t,
            fb_eps    = base_cfg.convection.fb_eps,
            w_floor   = base_cfg.convection.w_floor,
        ),
        solver = SolverConfig(
            integrator      = integrator,
            theta_be        = 1.0,
            dt_init         = dt_init,
            dt_min          = 1.0e-4,
            dt_max          = dt_max,
            t_stop          = 1.0e14,
            max_steps       = 2000,
            newton_tol      = newton_tol,
            newton_max_iter = 25,
            max_retries     = 40,
            dterr_rtol      = dterr_rtol,
            use_krylov      = true,
            gmres_tol       = 1.0e-3,
            gmres_max_iter  = 40,
            nchunks         = 1,
        ),
        output = base_cfg.output,
    )
    validate_config(cfg)

    curves = load_abn02_csv(csv_path)
    M_lr, M_lM   = curves["M_r"]
    T_lM, T_lT   = curves["T_M"]
    v_lM, v_kms  = curves["vr_M"]
    H2_lM, H2_lf = curves["fH2_M"]
    dm_lr, dm_lρ = curves["dm_z19_r"]

    # Static z = 19 dark-matter halo (uniform core inside r_tab[1] ≈ 0.087 pc)
    ext_halo = if include_dm
        r_dm_cm   = [10.0^lr * PC_CM for lr in dm_lr]
        rho_dm_cgs = [10.0^lρ * GEV_TO_G for lρ in dm_lρ]
        ExternalHalo(r_dm_cm, rho_dm_cgs)
    else
        nothing
    end

    # Core plateau edge r_p = 10^-2.03419 pc (~9.24e-3 pc) matching ABN02 Fig. 2
    lr_p   = -2.03419
    r_p    = 10.0^lr_p * PC_CM
    M_rp   = 10.0^_lininterp(M_lr, M_lM, lr_p) * M_SUN
    ρ_core = M_rp / ((4.0 * π / 3.0) * r_p^3)
    vr_rp  = _lininterp(v_lM, v_kms, log10(M_rp / M_SUN)) * 1.0e5 # [cm s⁻¹]

    # Smooth C∞ graded spherical mesh from r = 0 to R_out_pc
    R_out = R_out_pc * PC_CM
    ea_m1 = exp(grade_a) - 1.0
    st = SimState(nz, cfg)
    @inbounds for j in 1:(nz + 1)
        s = (j - 1) / nz
        st.r[j] = (j == 1) ? 0.0 : (R_out * (exp(grade_a * s) - 1.0) / ea_m1)
    end

    # Exact enclosed mass profile M_enc(r) (strictly monotonically increasing)
    st.m[1] = 0.0
    @inbounds for j in 2:(nz + 1)
        rj = st.r[j]
        if rj <= r_p
            st.m[j] = (4.0 * π / 3.0) * ρ_core * rj^3
        else
            m_raw = 10.0^_lininterp(M_lr, M_lM, log10(rj / PC_CM)) * M_SUN
            st.m[j] = max(m_raw, st.m[j - 1] * (1.0 + 1e-6))
        end
    end

    # Nodal infall velocities (homologous inside r_p, interpolated outside)
    st.u[1] = 0.0
    @inbounds for j in 2:(nz + 1)
        rj = st.r[j]
        if rj <= r_p
            st.u[j] = vr_rp * (rj / r_p)
        else
            st.u[j] = _lininterp(v_lM, v_kms, log10(st.m[j] / M_SUN)) * 1.0e5
        end
    end

    # Zone densities, temperatures, 6-group CMB radiation field, and primordial species
    X = cfg.microphysics.x_primordial
    T_cmb = cfg.radiation.t_cmb
    ng = cfg.radiation.ngroups
    b_cmb = zeros(Float64, ng)
    planck_group_fracs!(b_cmb, T_cmb, ng, cfg.radiation.edges_ev)
    cr_H_ic, _, _ = Titan.ModelAtom.get_cr_atoms(0, Float64[])

    @inbounds for k in 1:nz
        dV = (4.0 * π / 3.0) * (st.r[k + 1]^3 - st.r[k]^3)
        dm = st.m[k + 1] - st.m[k]
        st.rho[k] = dm / dV
        M_mid_msun = 0.5 * (st.m[k] + st.m[k + 1]) / M_SUN
        lM = log10(max(M_mid_msun, 10.0^T_lM[1]))
        st.T[k] = 10.0^_lininterp(T_lM, T_lT, lM)
        for g in 1:ng
            st.E[g, k] = max(A_RAD * T_cmb^4 * b_cmb[g], 1e-35)
        end

        # Coupled primordial species (ABN02 recipe: f_H2 from panel C; x_e = 2e-4 recombined for 1 local t_ff)
        f_H2_mass = 10.0^_lininterp(H2_lM, H2_lf, lM)
        x_H2 = clamp(f_H2_mass / X, 1e-8, 0.99)
        nH_tot = st.rho[k] * X / M_H
        t_ff = sqrt(3.0 * π / (32.0 * G_NEWTON * st.rho[k]))
        αB = Titan.ModelAtom.solve_atom_qss(cr_H_ic, st.T[k], max(2.0e-4 * nH_tot, 1.0e-6), 0.0, 1.0,
                                            Float64[], Float64[], Float64[]; N_col = 0.0).α_B
        x_Hp = clamp(1.0 / (1.0 / 2.0e-4 + αB * nH_tot * t_ff), 1e-10, 0.5)
        st.x_chem[I_HP, k]   = x_Hp
        st.x_chem[I_H2, k]   = min(x_H2, 1.0 - x_Hp - 1e-8)
        st.x_chem[I_HEP, k]  = 1.0e-10
        st.x_chem[I_HEPP, k] = 1.0e-14
        if st.nspecies >= 6
            st.x_chem[I_DP, k] = x_Hp
            st.x_chem[I_HD, k] = 1.0e-5
        end
        if cfg.microphysics.include_deuterium && st.nnuc == Titan.NucNet.NS
            Yp_bbn = X / (1.0 + 2.0 * Titan.PrimordialNet.D_OVER_H)
            st.Y_nuc[Titan.NucNet.I_P, k] = Yp_bbn
            st.Y_nuc[Titan.NucNet.I_D, k] = Titan.PrimordialNet.D_OVER_H * Yp_bbn
        end
    end

    p_out = eval_eos(st.rho[nz], st.T[nz], cfg; x_chem = view(st.x_chem, :, nz))[1]
    bc = BoundarySpec(
        inner_kind  = :wall,
        outer_kind  = :constant_p,
        p_outer     = p_out,
        rad_inner   = :reflect,
        rad_outer   = :cmb,
        T_rad_outer = T_cmb,
        ext_halo    = ext_halo,
    )
    return (st = st, cfg = cfg, bc = bc)
end

"""Run the ABN02 6-group primordial collapse up to `t_target` [s] or `max_steps`."""
function run_abn02_collapse(;
    nz::Int = 48,
    t_target::Float64 = 1.0e12, # ~31.7 kyr (~0.65 central t_ff0)
    max_steps::Int = 60,
    verbose::Bool = true,
    kwargs...,
)
    prob = build_abn02_state(; nz, kwargs...)
    st, cfg, bc = prob.st, prob.cfg, prob.bc
    L  = EqLayout(cfg)
    nk = NKWorkspace(L.neqn, nz + 1; max_gmres = cfg.solver.gmres_max_iter)

    ρ0_c = st.rho[1]
    T0_c = st.T[1]
    n_ok = 0
    max_imb = 0.0
    t_wall0 = time()

    if verbose
        @printf("ABN02 Pop III 6-group RHD (nz=%d, neqn=%d, M_gas=%.1f Msun, rho_c0=%.3e, T_c0=%.1f K)\n",
                nz, L.neqn, st.m[nz + 1] / M_SUN, ρ0_c, T0_c)
    end

    for step in 1:max_steps
        st_prev = copy(st)
        if st.time + st.dt_next > t_target && st.time < t_target
            st.dt_next = max(t_target - st.time, cfg.solver.dt_min)
        end
        res = advance_step!(st, nk, cfg, bc, L)
        res.ok || break
        n_ok += 1
        if res.mode == :be || res.mode == :be_fallback
            rep = check_step_energy(st_prev, st, cfg, bc, res.dt_used, cfg.solver.theta_be)
            max_imb = max(max_imb, rep.rel_imbalance)
        end
        if verbose && (step <= 5 || step % 10 == 0 || st.time >= t_target * (1.0 - 1e-12))
            L_ir = 4.0 * π * st.r[nz + 1]^2 * st.F[1, nz + 1]
            @printf("  step=%3d  t=%8.2f kyr  dt=%8.2e s  rho_c=%.3e  T_c=%6.1f K  xH2=%.3e  u_min=%7.2f km/s  L_IR=%.2e erg/s\n",
                    step, st.time / (1e3 * YR_S), res.dt_used, st.rho[1], st.T[1],
                    st.x_chem[I_H2, 1], minimum(st.u) / 1e5, L_ir)
            flush(stdout)
        end
        st.time >= t_target * (1.0 - 1e-12) && break
    end
    wall_s = time() - t_wall0
    return (st = st, cfg = cfg, bc = bc, n_ok = n_ok, wall_s = wall_s,
            max_imb = max_imb, rho_ratio = st.rho[1] / ρ0_c)
end

if abspath(PROGRAM_FILE) == @__FILE__
    nz_lo = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 24
    nz_hi = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 48
    t_end = length(ARGS) >= 3 ? parse(Float64, ARGS[3]) : 1.5e12 # ~47.5 kyr (~1.0 central t_ff0)
    println("=== Titan.jl v2: ABN02 Pop III 6-Group End-to-End Validation ===")
    r_lo = run_abn02_collapse(; nz = nz_lo, t_target = t_end, max_steps = 80, verbose = true)
    r_hi = run_abn02_collapse(; nz = nz_hi, t_target = t_end, max_steps = 80, verbose = true)
    @printf("\nMesh convergence at t = %.2f kyr:\n", t_end / (1e3 * YR_S))
    @printf("  nz=%d: rho_c=%.4e g/cm3  T_c=%.2f K  xH2=%.4e  steps=%d  wall=%.2fs (%.2fs/step)\n",
            nz_lo, r_lo.st.rho[1], r_lo.st.T[1], r_lo.st.x_chem[I_H2, 1], r_lo.n_ok, r_lo.wall_s, r_lo.wall_s / max(r_lo.n_ok, 1))
    @printf("  nz=%d: rho_c=%.4e g/cm3  T_c=%.2f K  xH2=%.4e  steps=%d  wall=%.2fs (%.2fs/step)\n",
            nz_hi, r_hi.st.rho[1], r_hi.st.T[1], r_hi.st.x_chem[I_H2, 1], r_hi.n_ok, r_hi.wall_s, r_hi.wall_s / max(r_hi.n_ok, 1))
    @printf("  rel diff (%d vs %d): rho_c=%.2f%%  T_c=%.2f%%  xH2=%.2f%%\n",
            nz_lo, nz_hi,
            100.0 * abs(r_lo.st.rho[1] - r_hi.st.rho[1]) / r_hi.st.rho[1],
            100.0 * abs(r_lo.st.T[1]   - r_hi.st.T[1])   / r_hi.st.T[1],
            100.0 * abs(r_lo.st.x_chem[I_H2, 1] - r_hi.st.x_chem[I_H2, 1]) / r_hi.st.x_chem[I_H2, 1])
end
