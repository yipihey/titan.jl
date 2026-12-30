module ABN02
using ..Constants, ..Config, ..State, ..Gravity, ..MultigroupRad, ..PrimordialNet, ..Residuals
using ..MeshMotion: zone_volume
import ..ModelAtom
using ..H2Levels: H2Tables
include("CloudSupport.jl")
include("RedDensity.jl")

const GEV_TO_G = 1.7826619216279e-24  # 1 GeV/c² in grams

_figure(epoch) = joinpath(@__DIR__, "..", "..", "data", "abn02_$(epoch)_fig2.csv")

"""Parse the digitized profiles of one output in ABN02 Figure 2."""
function load_abn02_csv(csv_path::AbstractString = _figure(:red))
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

# r_i = h sinh(i b) / sinh(b) is odd about the origin. Widths are
# proportional to cosh((i-1/2)b), so they increase smoothly from the
# centre. The endpoint ratio increases from n to infinity. For b > 0
# it exceeds exp((n-1)b), which gives the upper bracket below.
function _sinh_faces!(r, h, R)
    n = length(r)-1
    n >= 2 && 0 < h <= R/n && isfinite(R) ||
        throw(ArgumentError("Need a positive first radius no larger than the mean width"))
    r[1],r[2],r[end] = 0.0,h,R
    if h == R/n
        for i in 2:n-1
            r[i+1] = i*h
        end
        return r
    end
    ratio = R/h
    isfinite(ratio) || throw(ArgumentError("Unrepresentable radial extent"))
    lo,hi = 0.0,log(ratio)/(n-1)
    # Stop at adjacent representable parameters, without a physical cutoff.
    while nextfloat(lo) < hi
        mid = (lo+hi)/2
        if sinh(n*mid)/sinh(mid) < ratio
            lo = mid
        else
            hi = mid
        end
    end
    for i in 2:n-1
        r[i+1] = h*(sinh(i*hi)/sinh(hi))
    end
    r
end

function _sample_gas!(st,k,curves,X,plateau_mass=0.0)
    T_lM, T_lT = curves["T_M"]
    lM = log10(max(0.5 * (st.m[k] + st.m[k+1]) / M_SUN,plateau_mass,10.0^T_lM[1]))
    st.T[k] = 10.0^_lininterp(T_lM,T_lT,lM)
    # Panel C gives mass fraction, Titan counts H nuclei bound in H₂.
    x = 10.0^_lininterp(curves["fH2_M"]...,lM) / X
    0 < x < 1-st.x_chem[I_HP,k] || throw(ArgumentError("Invalid ABN02 hydrogen abundance in shell $k"))
    st.x_chem[I_H2,k] = x
end

"""
Build an ABN02 `SimState`, `TitanConfig`, and `BoundarySpec` (with static `z = 19`
`ExternalHalo`) from Figure 2. Use `epoch=:z19` for the first output, or `:red` (historical
default) for gas nine Myr later in the same static halo. For a logarithmic
grid, `core_cells` of the `nz` shells divide the radius from zero to the
inner edge of the logarithmic grid into equal widths. `refine_log=(N,P)`
divides each of the first N logarithmic shells into P equal log widths.
`bisect_log=N` is the original spelling for `refine_log=(N,2)`.
With `grade_log=N`, vary log width linearly across the last N refined
and first N unrefined shells before the optional band subdivision.
An optional `refine_band=(first,last,subparts)` subdivides a contiguous
range of one-based shells after the prefix subdivision, excluding core cells.
The extra shells count toward `nz`. With `spacing=:sinh`
the first face after zero is at `inner_radius` and the grid grades
continuously towards logarithmic spacing. Specify either an outer radius
(default 22.55 pc) or a total gas mass in solar units. The latter inverts
panel B. With `red_density=true` the red inflow integrates panel A
between mass landmarks instead of differencing panel B. Panels C–E can end earlier and then hold their last values.
"""
function build_abn02_state(;
    nz::Int = 48,
    R_out_pc::Union{Nothing,Real} = nothing,
    cloud_msun::Union{Nothing,Real} = nothing,
    red_density::Bool = false,
    transient_ir::Bool = false, matched_ir::Bool = false, reconstruct_ir::Bool = false,
    ir_rings::Int = 1,
    grade_a::Float64 = 10.5,
    config_path::AbstractString = joinpath(@__DIR__, "..", "..", "configs", "popiii_default.toml"),
    epoch::Symbol = :red,
    csv_path::AbstractString = _figure(epoch),
    inner_radius::Union{Nothing,Float64} = nothing,
    core_cells::Int = 1,
    bisect_log::Int = 0,
    refine_log::Union{Nothing,Tuple{Int,Int}} = nothing,
    grade_log::Int = 0,
    refine_band::Union{Nothing,NTuple{3,Int}} = nothing,
    spacing::Symbol = :log,
    support_msun::Union{Nothing,Real} = nothing,
    solver::Union{Nothing,SolverConfig} = nothing,
    mesh_mode::Symbol = :lagrangian,
    include_dm::Bool = true,
    include_convection::Bool = false,
    include_h2_ali::Bool = false,
    h2_tables::Union{Nothing,H2Tables} = nothing,
    h2_spectrum::Union{Nothing,Symbol} = nothing,
    include_nucnet::Bool = false,
    include_neutrinos::Bool = false,
    integrator::Symbol = :trbdf2,
    dt_init::Float64 = 2.0e6,
    dt_max::Float64 = 1.0e13,
    newton_tol::Float64 = 1.0e-6,
    dterr_rtol::Float64 = 0.05,
)
    epoch in (:red,:z19) || throw(ArgumentError("Unknown ABN02 epoch $epoch"))
    red_density && !(epoch === :red && inner_radius !== nothing && cloud_msun !== nothing) &&
        throw(ArgumentError("Red density requires a red inflow with explicit cloud_msun"))
    nz >= 2 || throw(ArgumentError("ABN02 needs at least two zones"))
    1 <= core_cells < nz || throw(ArgumentError("Need at least one core and one outer shell"))
    inner_radius === nothing && core_cells != 1 &&
        throw(ArgumentError("Core subdivision requires a logarithmic grid"))
    spacing in (:log,:sinh) || throw(ArgumentError("Unknown cloud spacing"))
    refine_log !== nothing && bisect_log != 0 &&
        throw(ArgumentError("Choose either refine_log or bisect_log"))
    count,parts = something(refine_log,(bisect_log,2))
    parent_nz = nz
    if refine_band !== nothing
        lo,hi,n = refine_band
        spacing === :log && inner_radius !== nothing && core_cells < lo <= hi <= nz &&
            2 <= n <= 1 + (nz-hi)÷(hi-lo+1) ||
            throw(ArgumentError("Band must fit the logarithmic parent grid with at least two parts"))
        parent_nz -= (hi-lo+1)*(n-1)
    end
    minimum_count = isnothing(refine_log) ? 0 : 1
    parts>=2 && minimum_count <= count <= (parent_nz-core_cells)÷parts ||
        throw(ArgumentError("Log subdivision must fit the available shells"))
    0 <= grade_log <= min(count*parts,parent_nz-core_cells-count*parts) ||
        throw(ArgumentError("Grading needs enough shells on each side of the log subdivision"))
    count > 0 && (spacing !== :log || inner_radius === nothing) &&
        throw(ArgumentError("Logarithmic subdivision needs a logarithmic grid"))
    spacing === :sinh && (inner_radius === nothing || core_cells != 1) &&
        throw(ArgumentError("Sinh spacing needs an inner radius and a single first shell"))
    base_cfg = load_config(config_path)
    if transient_ir || matched_ir || reconstruct_ir || ir_rings != 1
        d = config_to_dict(base_cfg)
        d["mesh"]["mode"] = String(mesh_mode)
        d["mesh"]["regular_centre"] = true
        d["radiation"]["transient_ir"] = true
        ir_rings != 1 && (d["radiation"]["ir_rings"] = ir_rings)
        matched_ir && (d["radiation"]["matched_ir"] = true)
        reconstruct_ir && (d["radiation"]["reconstruct_ir"] = true)
        base_cfg = config_from_dict(d)
    end
    ali = include_h2_ali || base_cfg.microphysics.include_h2_ali || h2_tables !== nothing
    sha = h2_tables === nothing ? "" : h2_tables.source_sha256
    ali && isempty(sha) && throw(ArgumentError("H₂ transfer requires verified line and collision tables"))
    expected = base_cfg.microphysics.h2_tables_sha256
    isempty(expected) || expected == sha || throw(ArgumentError("H₂ table manifest differs from configuration"))
    cfg = TitanConfig(
        mesh = MeshConfig(
            geometry       = base_cfg.mesh.geometry,
            mode           = mesh_mode,
            regular_centre = true,
            inner_mass     = 0.0,
            outer_bc       = inner_radius === nothing ? :constant_p : :inflow,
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
            include_h2_ali    = ali,
            h2_tables_sha256  = sha,
            h2_spectrum       = something(h2_spectrum,base_cfg.microphysics.h2_spectrum),
            cia_tables_sha256 = base_cfg.microphysics.cia_tables_sha256,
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
        solver = solver !== nothing ? solver : SolverConfig(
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
    dm_lr, dm_lρ = curves["dm_z19_r"]

    # Static z = 19 dark-matter halo (uniform core inside r_tab[1] ≈ 0.087 pc)
    ext_halo = if include_dm
        r_dm_cm   = [10.0^lr * PC_CM for lr in dm_lr]
        rho_dm_cgs = [10.0^lρ * GEV_TO_G for lρ in dm_lρ]
        ExternalHalo(r_dm_cm, rho_dm_cgs)
    else
        nothing
    end

    # Preserve panel B mass at the first resolved radius (z19), or at
    # the end of the flat density plateau (red). Use its mean density inside.
    lr_p = epoch === :z19 ? first(M_lr) : curves["n_r"][1][2]
    all(>(0),diff(M_lM)) || throw(ArgumentError("Non-increasing ABN02 enclosed mass"))
    r_p    = 10.0^lr_p * PC_CM
    M_rp   = 10.0^_lininterp(M_lr, M_lM, lr_p) * M_SUN
    if cloud_msun !== nothing
        R_out_pc === nothing || throw(ArgumentError("Specify only one cloud extent"))
        M_rp/M_SUN <= cloud_msun <= 10.0^last(M_lM) ||
            throw(ArgumentError("Cloud mass outside the resolved ABN02 envelope"))
        # Invert exactly the interpolant used below. No independent radius fit.
        R_out_pc = 10.0^_lininterp(M_lM,M_lr,log10(Float64(cloud_msun)))
    end
    R_out_pc = Float64(something(R_out_pc,22.55))
    0 < R_out_pc <= 10.0^last(M_lr) || throw(ArgumentError("Radius outside the ABN02 mass profile"))
    ρ_core = M_rp / ((4.0 * π / 3.0) * r_p^3)
    # Panel E resolves velocities inside the first panel B radius at z19.
    # Extend only its unresolved part homologously to zero at the origin.
    r_v = epoch === :z19 ? r_p * cbrt(10.0^first(v_lM) * M_SUN / M_rp) : r_p
    v_v = epoch === :z19 ? first(v_kms) : _lininterp(v_lM,v_kms,log10(M_rp / M_SUN))

    # Every recipe integrates the sphere from r = 0 to R_out_pc.
    R_out = R_out_pc * PC_CM
    st = SimState(nz, cfg; nh2lev=ali ? length(h2_tables.model.levels) : 0)
    st.r[1] = 0.0
    if inner_radius === nothing
        grade_a > 0 || throw(ArgumentError("grade_a must be positive"))
        ea_m1 = exp(grade_a) - 1.0
        @inbounds for j in 2:(nz + 1)
            s = (j - 1) / nz
            st.r[j] = R_out * (exp(grade_a * s) - 1.0) / ea_m1
        end
    elseif spacing === :sinh
        _sinh_faces!(st.r,inner_radius,R_out)
    else
        0 < inner_radius < R_out || throw(ArgumentError("invalid inner radius"))
        # Evaluate every original face with the original integer index and
        # denominator. Insertions use fractional indices on that same grid.
        outer = parent_nz - core_cells - count*(parts-1)
        radius(i) = 10.0^(log10(inner_radius) + i / outer * (log10(R_out) - log10(inner_radius)))
        for i in 0:outer
            j = core_cells + 1 + i + min(i,count)*(parts-1)
            st.r[j] = radius(i)
            if i < count
                for p in 1:parts-1
                    st.r[j+p] = radius(i+p/parts)
                end
            end
        end
        st.r[parent_nz+1] = R_out
        if grade_log > 0
            # Integrate a linear log-width ramp from 1 to parts. The integral
            # is N*(1+parts), so the two bounding faces remain unchanged.
            N = grade_log
            left = core_cells + 1 + count*parts - N
            span = log(st.r[left+2N]/st.r[left])
            for q in 1:(2N-1)
                fraction = (q + (parts-1)*q^2/(4N))/(N*(1+parts))
                st.r[left+q] = st.r[left]*exp(span*fraction)
            end
        end
        if refine_band !== nothing
            # Populate backwards so original faces are copied bit for bit.
            lo,hi,n = refine_band
            for k in parent_nz:-1:lo
                a,b = st.r[k],st.r[k+1]
                j = k + (min(k,hi)-lo+1)*(n-1)
                st.r[j+1] = b
                if k <= hi
                    for p in 1:n-1
                        st.r[j+1-p] = b*(a/b)^(p/n)
                    end
                end
            end
        end
        for i in 1:(core_cells - 1)
            st.r[i+1] = st.r[core_cells+1] * (i / core_cells)
        end
    end
    all(>(0),diff(st.r)) || throw(ArgumentError("Unresolved radial shell"))

    fit_density = red_density ? _red_density(curves,R_out_pc,M_rp) : nothing
    if red_density
        @info "Red density fit" log_slope_factors=fit_density.powers
    end
    st.m[1] = 0.0
    @inbounds for j in 2:(nz + 1)
        rj = st.r[j]
        if rj <= r_p
            st.m[j] = (4.0 * π / 3.0) * ρ_core * rj^3
        elseif red_density
            st.m[j] = _red_mass(fit_density,rj)
        else
            st.m[j] = 10.0^_lininterp(M_lr, M_lM, log10(rj / PC_CM)) * M_SUN
        end
        st.m[j] > st.m[j-1] || throw(ArgumentError("Unresolved shell mass at interface $j"))
    end

    # Report endpoint assumptions even if the last zone midpoint is inside.
    for field in ("fH2_M","T_M","vr_M")
        limit = 10.0^last(curves[field][1])
        if st.m[end]/M_SUN > limit
            @info "ABN02 holds the last plotted value beyond its mass range" field limit_msun=limit edge_msun=st.m[end]/M_SUN
        end
    end

    # Zone densities, temperatures, 6-group CMB radiation field, and primordial species
    X = cfg.microphysics.x_primordial
    T_cmb = cfg.radiation.t_cmb
    ng = cfg.radiation.ngroups
    b_cmb = zeros(Float64, ng)
    planck_group_fracs!(b_cmb, T_cmb, ng, cfg.radiation.edges_ev)
    if cfg.radiation.transient_ir
        inner_radius !== nothing && A_RAD*T_cmb^4*b_cmb[1]>=1e-35 ||
            throw(ArgumentError("Transient IR starts from the unmodified incident bath on the fixed cloud"))
    end
    cr_H_ic, _, _ = ModelAtom.get_cr_atoms(0, Float64[])

    @inbounds for k in 1:nz
        # Use the prescribed density throughout the unresolved uniform core.
        # Differencing enclosed masses and dividing by another difference
        # introduces pressure gradients where the analytic profile is flat.
        # A shell straddling r_p still needs its full mass and volume.
        st.rho[k] = if st.r[k+1] <= r_p
            ρ_core
        else
            (st.m[k+1] - st.m[k]) / zone_volume(st.r[k],st.r[k+1],true)
        end
        for g in 1:ng
            st.E[g, k] = max(A_RAD * T_cmb^4 * b_cmb[g], 1e-35)
        end

        # The red recipe needs temperature before its recombination estimate.
        # Restore the v1 red plateau. Within the uniform-density core
        # the edge composition and T also set the recombination estimate.
        _sample_gas!(st,k,curves,X,epoch === :red ? M_rp/M_SUN : 0.0)
        # Ionization was not plotted. Retain the v1 z19 assumption and
        # the historical red prescription (recombination for one local t_ff).
        x_Hp = if epoch === :z19
            1.0e-4
        else
            nH_tot = st.rho[k] * X / M_H
            t_ff = sqrt(3.0 * π / (32.0 * G_NEWTON * st.rho[k]))
            αB = ModelAtom.solve_atom_qss(cr_H_ic, st.T[k], max(2.0e-4 * nH_tot, 1.0e-6), 0.0, 1.0,
                                         Float64[], Float64[], Float64[]; N_col = 0.0).α_B
            clamp(1.0 / (1.0 / 2.0e-4 + αB * nH_tot * t_ff), 1e-10, 0.5)
        end
        st.x_chem[I_H2,k] < 1 - x_Hp || throw(ArgumentError("Invalid ABN02 hydrogen abundance in shell $k"))
        st.x_chem[I_HP, k]   = x_Hp
        st.x_chem[I_HEP, k]  = 1.0e-10
        st.x_chem[I_HEPP, k] = 1.0e-14
        if st.nspecies >= 6
            st.x_chem[I_DP, k] = x_Hp
            st.x_chem[I_HD, k] = 1.0e-5
        end
    end

    if support_msun !== nothing
        epoch === :z19 && inner_radius !== nothing && 0 < support_msun < Inf ||
            throw(ArgumentError("Core support requires a positive z19 match mass on a fixed grid"))
        fit = _supported_core!(st,cfg,ext_halo,curves,support_msun)
        r_v = _mass_radius(st,10.0^first(v_lM)*M_SUN)
        @info "ABN02 initial pressure support" fit mass_msun=st.m[fit.n+1]/M_SUN
    end
    # Resample signed velocity and the comoving CMB dipole on the final masses.
    st.u[1] = 0.0
    @inbounds for j in 2:(nz + 1)
        rj = st.r[j]
        if rj <= r_v
            st.u[j] = (v_v * 1.0e5) * (rj / r_v)
        else
            st.u[j] = _lininterp(v_lM, v_kms, log10(st.m[j] / M_SUN)) * 1.0e5
        end
    end
    # The inflowing red cloud sees the same lab-isotropic bath as z19.
    # A zero comoving flux instead creates an initial radiation pulse.
    if epoch === :z19 || inner_radius !== nothing
        w = planck_dB_group_fracs!(zeros(ng), T_cmb, ng, cfg.radiation.edges_ev)
        for j in eachindex(st.u), g in 1:ng
            st.F[g,j] = -st.u[j] * ((4/3) * A_RAD * T_cmb^4 * w[g])
        end
    end

    if inner_radius !== nothing
        # The fixed reservoir is sampled at the boundary, not in the final
        # cell. With log-linear M(r), dM/dr = (d log M/d log r) M/r.
        # At a tabulated radius use the slope approaching from inside.
        ρ_out = if red_density
            last(fit_density.rho)
        elseif R_out <= r_p
            ρ_core
        else
            i = searchsortedfirst(10.0 .^ M_lr,R_out_pc)
            slope = (M_lM[i]-M_lM[i-1])/(M_lr[i]-M_lr[i-1])
            slope * st.m[end] / (4π*R_out^3)
        end
        T_out = 10.0^_lininterp(T_lM,T_lT,log10(st.m[end]/M_SUN))
        bc = BoundarySpec(inner_kind = :wall, outer_kind = :inflow, u_outer = st.u[end],
            rho_outer = ρ_out, T_outer = T_out, rad_inner = :reflect,
            rad_outer = :cmb, T_rad_outer = T_cmb, ext_halo = ext_halo)
        return (; st, cfg, bc)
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

"""Production recipes. Changing resolution rebuilds the IC, never reinterprets a checkpoint."""
function production(problem::Symbol; nz=100, rtol=nothing, mode=nothing, inner_rsun=0.03,
                    core_cells=1, bisect_log=0, refine_log=nothing, refine_band=nothing, grade_log=0, spacing=:log, cloud_msun=nothing, red_density=false, transient_ir=false, matched_ir=false, reconstruct_ir=false, ir_rings=1, h2_tables=nothing, h2_spectrum=nothing, include_convection::Bool=true, support_msun=nothing)
    problem in (:abn02, :eulerian, :z19) || error("Unknown problem $problem")
    fixed = problem != :abn02
    epoch = problem == :z19 ? :z19 : :red
    mesh_mode = something(mode, fixed ? :eulerian : :lagrangian)
    mesh_mode in (:lagrangian, :eulerian, :adaptive) || error("Unsupported mesh mode")
    tol = something(rtol, fixed ? 0.02 : 0.01)
    isfinite(tol) && tol > 0 || error("Invalid error tolerance")
    solver = SolverConfig(integrator=:trbdf2, theta_be=1.0, dt_init=2e6,
        dt_min=1e-4, dt_max=1e13, t_stop=fixed ? 1e15 : 1e14,
        max_steps=fixed ? 250000 : 200000, newton_tol=1e-6, newton_max_iter=25,
        max_retries=40, dterr_rtol=tol, use_krylov=true,
        gmres_tol=fixed ? 1.5e-5 : 1e-3, gmres_max_iter=40, nchunks=1)
    build_abn02_state(; nz, epoch, cloud_msun, red_density, transient_ir, matched_ir, reconstruct_ir, ir_rings, mesh_mode, solver, h2_tables, h2_spectrum, core_cells, bisect_log, refine_log, refine_band, grade_log, spacing, support_msun, include_dm=true, include_convection,
        include_nucnet=true, include_neutrinos=true,
        inner_radius=fixed ? inner_rsun * R_SUN : nothing)
end
end
