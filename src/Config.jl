"""
Typed, immutable configuration structs and TOML serialization for Titan.jl v2.

Zero ENV-based physics switches: every numerical, mesh, radiation, microphysics,
convection, and solver parameter is an explicit typed field of `TitanConfig`.
"""
module Config

using TOML
using ..Constants: DEFAULT_MG6_EDGES_EV

Base.@kwdef struct MeshConfig
    geometry::Symbol       = :spherical    # :planar or :spherical
    mode::Symbol           = :eulerian     # :eulerian, :lagrangian, :prescribed, :adaptive
    regular_centre::Bool   = true          # r[1] = 0, u[1] = 0, F[g,1] = 0
    inner_mass::Float64    = 0.0           # central point mass [g]
    outer_bc::Symbol       = :free         # :free, :wall, :constant_p, :infall
    outer_pressure::Float64 = 0.0          # boundary gas pressure [dyn cm⁻²]
end

Base.@kwdef struct HydroConfig
    # TITAN tensor artificial viscosity (popiii-proto production mode AVZONE=2, AVTENSION=0; see Residuals.av_stress)
    av_zone::Float64       = 2.0           # viscous length l = av_zone × zone width (r[k+1]-r[k]) (proto AVZONE = 2)
    cq1::Float64           = 0.0           # linear (sound-speed) coefficient
    cq2::Float64           = 1.0           # quadratic (compression) coefficient
    cqvis::Float64         = 4.0 / 3.0     # stress-tensor coefficient (TITAN start*.f: 4/3)
    gravity::Symbol        = :newtonian    # :none, :newtonian, :tov_1pn
    compatible_gravity_work::Bool = false  # experimental, fixed spherical Newtonian grid
    compensated_density::Bool = false     # retain rounded increments in fixed-grid gas storage
    balanced_isotope_flux::Bool = false  # bounded nuclear faces preserving the donor baryon sum
    hydrostatic::Bool      = false         # drop du/dt in momentum row
end

Base.@kwdef struct RadiationConfig
    enabled::Bool          = true
    closure::Symbol        = :vef          # :vef (Bezier tangent-ray VEF) or :m1 (local Levermore M1 + Auer sphericality)
    ngroups::Int           = 6             # 1 = grey, 6 = default Pop III (IR|opt|LW|HI|HeI|HeII)
    edges_ev::Vector{Float64} = collect(DEFAULT_MG6_EDGES_EV)
    t_cmb::Float64         = 54.5          # outer incident blackbody temperature [K]
    outer_bc::Symbol       = :cmb          # :cmb, :zero_incident, :marshak
    slab_flux::Bool        = true          # blend toward geometric interface opacity at high depth
    slab_tie::Bool         = true          # thin-zone flux tie on slab operator
    flux_tie_lo::Float64   = 0.1           # lower optical-depth ramp for flux tie
    flux_tie_hi::Float64   = 1.0           # upper optical-depth ramp for flux tie
    transient_ir::Bool     = false        # experimental angular history for group 1 on a fixed sphere
    compensated_exchange::Bool = false    # carry all group remainders through storage and absorption
    reconstruct_ir::Bool   = false        # reconstruct intensity within each old half chord
    matched_ir::Bool       = false        # propagate moment power into outward group 1 rays
    ir_rings::Int          = 1            # impact rings per radial interval for transient IR
    lya_pressure::Bool     = false         # resonant Lyα force multiplier omitted (see docs/MISSING_PHYSICS.md)
    compton::Bool          = false         # Compton energy exchange
end

Base.@kwdef struct MicrophysicsConfig
    eos::Symbol            = :free_energy  # :ideal or :free_energy
    gamma_ideal::Float64   = 5.0 / 3.0     # only used when eos == :ideal
    mu_ideal::Float64      = 1.0           # mean molecular weight for :ideal [m_H]
    x_primordial::Float64  = 0.75          # hydrogen mass fraction X
    y_primordial::Float64  = 0.25          # helium mass fraction Y
    opacity::Symbol        = :multigroup_primordial # :constant, :powerlaw, :multigroup_primordial
    kappa_const::Float64   = 0.4           # cm² g⁻¹ for :constant
    kappa_scat_frac::Float64 = 0.0         # scattering fraction for :constant
    kinetics::Symbol       = :primordial_coupled # :none, :lte, :primordial_coupled
    include_deuterium::Bool = true         # D, D⁺, HD inside PrimordialNet
    include_h2_ali::Bool   = false         # legacy when no levels and no input identifier
    h2_tables_sha256::String = ""           # SHA-256 of verified line and collision file manifest
    h2_spectrum::Symbol = :dunham           # thermodynamic levels, independent of the transfer subset
    cia_tables_sha256::String = ""          # empty preserves historical clouds without binary continuum
    include_nucnet::Bool   = true          # CF88 + WFHZ78/Timmes nuclear burning through ⁵⁶Ni + ⁴He photodisintegration
    include_neutrinos::Bool = true         # Itoh+96 thermal neutrino cooling
    metal_eos_mode::Symbol = :exact        # :exact (stack IFT + table warm-start) or :spline (fast 3D Hermite table)
end

Base.@kwdef struct ConvectionConfig
    enabled::Bool          = true
    alpha_mlt::Float64     = 1.5           # mixing length l / H_P
    alpha_d::Float64       = 1.0           # species mixing D = α_D l w / 3
    alpha_t::Float64       = 1.0           # turbulent diffusion of w²
    fb_eps::Float64        = 0.0           # Fischer-Burmeister smoothing ε/c_s (0.0 = exact unsmoothed FB)
    w_floor::Float64       = 1.0e-4        # DTERR / Newton scaling floor w_floor * c_s
end

Base.@kwdef struct SolverConfig
    integrator::Symbol     = :trbdf2       # :trbdf2 or :be
    theta_be::Float64      = 1.0           # implicitness for :be (1.0 = backward Euler, 0.5 = CN)
    dt_init::Float64       = 1.0e3         # initial step size [s]
    dt_min::Float64        = 1.0e-9        # minimum allowed dt [s]
    dt_max::Float64        = 1.0e14        # maximum allowed dt [s]
    t_stop::Float64        = 1.0e14        # stop time [s]
    max_steps::Int         = 10_000        # max accepted steps
    newton_tol::Float64    = 1.0e-6        # relative step + residual tolerance
    newton_max_iter::Int   = 25
    h2_coupling_tol::Float64 = 1e-6         # default matches the production Newton tolerance
    h2_iteration::Symbol   = :picard       # :picard, :secant or :midpoint_secant
    h2_opaque_core::Bool   = false         # local transfer only in screened, continuum-dominated interiors
    h2_local_start::Bool   = false         # seed intermediate ALI solves with the held-field populations
    h2_precond_reuse::Bool = false         # reuse same-stage band preconditioner across consecutive H₂ refreshes
    max_retries::Int       = 40            # step halvings before abort
    dterr_rtol::Float64    = 0.03          # TR-BDF2 embedded error tolerance
    chemistry_rtol_factor::Float64 = 1.0   # multiplier for x_chem curvature only
    use_krylov::Bool       = true          # matrix-free GMRES with Ruiz-equilibrated band precond
    gmres_tol::Float64     = 1.0e-3
    gmres_max_iter::Int    = 40
    nchunks::Int           = 1             # deterministic chunk count for parallel sweeps
    precond_reuse_max::Int = 4             # max Shamanskii band-preconditioner reuses in GMRES (0 = rebuild every iter)
    precond_lw::Bool       = false         # angular response of the LW group in the right preconditioner
    correct_thermal_groups::Bool = false   # retry failed held-gas closure with a local radiation correction
    compensated_atomic_lines::Bool = false # direct line exchange below the MG6 H ionization edge
    precond_first_order_lresp::Bool = true # 1st-order LResp in band preconditioner (exact 2nd-order kept in jv_ad!)
    precond_schur_nuc::Bool = true         # block-Schur elimination of passive Y_nuc rows in band preconditioner
    isotope_projection::Symbol = :extended # :underflow keeps positive trace isotope rows active above the guard
end

Base.@kwdef struct OutputConfig
    checkpoint_every::Int  = 100
    snapshot_every::Int    = 50
    print_every::Int       = 10
    out_dir::String        = "output"
end

Base.@kwdef struct TitanConfig
    mesh::MeshConfig                 = MeshConfig()
    hydro::HydroConfig               = HydroConfig()
    radiation::RadiationConfig       = RadiationConfig()
    microphysics::MicrophysicsConfig = MicrophysicsConfig()
    convection::ConvectionConfig     = ConvectionConfig()
    solver::SolverConfig             = SolverConfig()
    output::OutputConfig             = OutputConfig()
end

"""Validate cross-field invariants of a `TitanConfig` and throw an informative error on mismatch."""
function validate_config(cfg::TitanConfig)
    0 <= cfg.convection.alpha_t < Inf || error("Invalid convection.alpha_t")
    cfg.mesh.geometry in (:planar, :spherical) || error("Invalid mesh.geometry: $(cfg.mesh.geometry)")
    cfg.mesh.mode in (:eulerian, :lagrangian, :prescribed, :adaptive) || error("Invalid mesh.mode: $(cfg.mesh.mode)")
    cfg.solver.isotope_projection in (:extended,:underflow) ||
        throw(ArgumentError("Unknown solver.isotope_projection"))
    if cfg.hydro.balanced_isotope_flux || cfg.solver.isotope_projection === :underflow
        cfg.microphysics.include_nucnet || throw(ArgumentError("Isotope transport requires the nuclear network"))
        cfg.hydro.balanced_isotope_flux && cfg.mesh.mode === :lagrangian &&
            throw(ArgumentError("A Lagrangian mesh has no advective isotope flux"))
    end
    cfg.hydro.compensated_density && cfg.mesh.mode !== :eulerian &&
        throw(ArgumentError("Density remainders require a fixed grid"))
    if cfg.hydro.compatible_gravity_work
        cfg.mesh.geometry == :spherical && cfg.mesh.mode == :eulerian &&
            cfg.mesh.regular_centre && cfg.mesh.inner_mass == 0 &&
            cfg.hydro.gravity == :newtonian && !cfg.hydro.hydrostatic ||
            error("Compatible gravity work requires dynamic Newtonian spherical Eulerian hydro with a regular centre")
    end
    cfg.hydro.gravity in (:none, :newtonian, :tov_1pn) || error("Invalid hydro.gravity: $(cfg.hydro.gravity)")
    cfg.microphysics.eos in (:ideal, :free_energy) || error("Invalid microphysics.eos: $(cfg.microphysics.eos)")
    cfg.microphysics.opacity in (:constant, :powerlaw, :high_t, :stellar_z0, :multigroup_primordial) || error("Invalid microphysics.opacity: $(cfg.microphysics.opacity)")
    cfg.microphysics.kinetics in (:none, :lte, :primordial_coupled) || error("Invalid microphysics.kinetics: $(cfg.microphysics.kinetics)")
    cfg.microphysics.metal_eos_mode in (:exact, :spline) || error("Invalid microphysics.metal_eos_mode: $(cfg.microphysics.metal_eos_mode)")
    m = cfg.microphysics
    m.h2_spectrum in (:dunham,:racppk) || error("Unknown H₂ thermodynamic spectrum")
    if m.h2_spectrum === :racppk
        m.eos === :free_energy && m.kinetics === :primordial_coupled &&
            !isempty(m.h2_tables_sha256) || error("RACPPK requires the coupled primordial EOS and H₂ tables")
    end
    if !isempty(cfg.microphysics.cia_tables_sha256)
        cfg.radiation.enabled && m.opacity === :multigroup_primordial &&
            m.kinetics === :primordial_coupled && !isempty(m.h2_tables_sha256) &&
            occursin(r"^[a-f0-9]{64}$",m.cia_tables_sha256) ||
            throw(ArgumentError("CIA requires coupled H₂, primordial multigroup opacity and a verified table manifest"))
    end
    cfg.solver.h2_iteration in (:picard,:secant,:midpoint_secant) ||
        throw(ArgumentError("Invalid H₂ iteration"))
    if cfg.solver.h2_opaque_core && (cfg.mesh.mode !== :eulerian || isempty(m.h2_tables_sha256))
        throw(ArgumentError("Opaque core screening requires Eulerian coupled H₂ transfer"))
    end
    if cfg.solver.h2_iteration === :midpoint_secant || cfg.solver.h2_local_start
        cfg.mesh.mode === :eulerian && cfg.solver.integrator === :trbdf2 ||
            throw(ArgumentError("H₂ stage prediction requires Eulerian TR-BDF2"))
    end
    if !isempty(cfg.microphysics.h2_tables_sha256)
        cfg.microphysics.include_h2_ali && occursin(r"^[a-f0-9]{64}$",cfg.microphysics.h2_tables_sha256) ||
            throw(ArgumentError("Expected H₂ ALI and a SHA-256 table manifest"))
        0 < cfg.solver.h2_coupling_tol < 1 || throw(ArgumentError("Invalid H₂ coupling tolerance"))
    elseif cfg.solver.h2_iteration !== :picard || cfg.solver.h2_local_start || cfg.solver.h2_precond_reuse
        throw(ArgumentError("H₂ acceleration requires coupled line transfer"))
    end
    cfg.solver.integrator in (:trbdf2, :be) || error("Invalid solver.integrator: $(cfg.solver.integrator)")
    cfg.solver.precond_reuse_max >= 0 || error("solver.precond_reuse_max must be ≥ 0")
    if cfg.solver.correct_thermal_groups
        cfg.mesh.mode === :eulerian && cfg.mesh.geometry === :spherical &&
            cfg.mesh.regular_centre && cfg.radiation.enabled && cfg.radiation.ngroups > 1 &&
            !isempty(cfg.microphysics.h2_tables_sha256) ||
            throw(ArgumentError("Thermal group correction requires coupled H₂ in a fixed spherical multigroup cloud"))
    end
    if cfg.solver.compensated_atomic_lines
        r = cfg.radiation
        cfg.solver.correct_thermal_groups && r.compensated_exchange &&
            cfg.microphysics.kinetics === :primordial_coupled &&
            r.ngroups==6 && Tuple(r.edges_ev)==Tuple(DEFAULT_MG6_EDGES_EV) ||
            throw(ArgumentError("Compensated atomic lines require primordial MG6, compensated exchange and thermal group correction"))
    end
    if cfg.solver.precond_lw
        r = cfg.radiation
        cfg.solver.use_krylov && r.enabled && r.ngroups==6 && Tuple(r.edges_ev)==Tuple(DEFAULT_MG6_EDGES_EV) &&
            cfg.mesh.mode===:eulerian && cfg.mesh.geometry===:spherical && cfg.mesh.regular_centre &&
            r.outer_bc===:cmb || throw(ArgumentError("LW preconditioning requires GMRES on a fixed spherical MG6 cloud"))
    end
    cfg.radiation.ir_rings > 0 || throw(ArgumentError("IR ring count must be positive"))
    cfg.radiation.closure in (:vef, :m1) || throw(ArgumentError("Invalid radiation.closure: $(cfg.radiation.closure)"))
    if (cfg.radiation.transient_ir || cfg.solver.precond_lw) && cfg.radiation.closure !== :vef
        throw(ArgumentError("Transient IR and LW preconditioning require radiation.closure == :vef"))
    end
    cfg.radiation.ir_rings != 1 && !cfg.radiation.transient_ir &&
        throw(ArgumentError("IR angular subdivision requires transient IR"))
    cfg.radiation.reconstruct_ir && !cfg.radiation.transient_ir &&
        throw(ArgumentError("Ray reconstruction requires transient IR"))
    cfg.radiation.compensated_exchange && !cfg.radiation.transient_ir &&
        throw(ArgumentError("Compensated exchange requires the fixed transient IR grid"))
    if cfg.radiation.matched_ir
        r = cfg.radiation
        r.transient_ir && 0 <= r.flux_tie_lo < r.flux_tie_hi < Inf ||
            throw(ArgumentError("Matched IR needs transient IR and an ordered flux transition"))
    end
    if cfg.radiation.transient_ir
        cfg.radiation.enabled && cfg.mesh.mode == :eulerian && cfg.mesh.geometry == :spherical &&
            cfg.mesh.regular_centre && cfg.radiation.outer_bc == :cmb &&
            cfg.radiation.t_cmb > 0 || throw(ArgumentError("Transient IR requires an illuminated fixed sphere from r=0"))
    end
    if cfg.radiation.enabled
        cfg.radiation.ngroups >= 1 || error("radiation.ngroups must be ≥ 1")
        if cfg.radiation.ngroups > 1
            length(cfg.radiation.edges_ev) == cfg.radiation.ngroups - 1 ||
                error("radiation.edges_ev length ($(length(cfg.radiation.edges_ev))) must equal ngroups - 1 ($(cfg.radiation.ngroups - 1))")
            issorted(cfg.radiation.edges_ev; lt = <) || error("radiation.edges_ev must be strictly increasing")
        end
    end
    0 < cfg.solver.dt_min <= cfg.solver.dt_max < Inf || error("Invalid solver dt bounds")
    0 < cfg.solver.dt_init < Inf || error("Invalid solver.dt_init")
    0 < cfg.solver.dterr_rtol < Inf || error("Invalid solver.dterr_rtol")
    0 < cfg.solver.dterr_rtol * cfg.solver.chemistry_rtol_factor < Inf ||
        error("Invalid effective chemistry tolerance")
    cfg.solver.nchunks >= 1 || error("solver.nchunks must be ≥ 1")
    # viscous heating cqvis ρ qm dudr² ≥ 0 needs qm ≥ 0, i.e. all four AV coefficients ≥ 0 (Residuals.av_stress)
    for (nm, v) in (("av_zone", cfg.hydro.av_zone), ("cq1", cfg.hydro.cq1), ("cq2", cfg.hydro.cq2), ("cqvis", cfg.hydro.cqvis))
        (isfinite(v) && v >= 0) || throw(ArgumentError("Invalid hydro.$nm = $v: the artificial-viscosity coefficients must be finite and ≥ 0 (viscous heating ≥ 0)"))
    end
    return cfg
end

# --- TOML serialization / deserialization ---------------------------------------------------------

_toml_val(x::Symbol) = String(x)
_toml_val(x) = x

function _struct_to_dict(s)
    d = Dict{String,Any}()
    for f in fieldnames(typeof(s))
        # Preserve the canonical bytes and hashes of historical inputs.
        s isa RadiationConfig && f === :closure && s.closure === :vef && continue
        s isa RadiationConfig && f === :ir_rings && s.ir_rings == 1 && continue
        s isa HydroConfig && f in (:compensated_density,:balanced_isotope_flux) && !getfield(s,f) && continue
        s isa SolverConfig && f === :isotope_projection && s.isotope_projection === :extended && continue
        s isa SolverConfig && f === :chemistry_rtol_factor && s.chemistry_rtol_factor == 1.0 && continue
        s isa MicrophysicsConfig && f === :h2_spectrum && s.h2_spectrum === :dunham && continue
        s isa RadiationConfig && f in (:transient_ir, :matched_ir, :reconstruct_ir, :compensated_exchange) && !getfield(s,f) && continue
        s isa SolverConfig && f in (:precond_lw,:correct_thermal_groups,:compensated_atomic_lines,:h2_local_start,:h2_precond_reuse,:h2_opaque_core) && !getfield(s,f) && continue
        d[String(f)] = _toml_val(getfield(s, f))
    end
    return d
end

function config_to_dict(cfg::TitanConfig)
    return Dict{String,Any}(
        "mesh"         => _struct_to_dict(cfg.mesh),
        "hydro"        => _struct_to_dict(cfg.hydro),
        "radiation"    => _struct_to_dict(cfg.radiation),
        "microphysics" => _struct_to_dict(cfg.microphysics),
        "convection"   => _struct_to_dict(cfg.convection),
        "solver"       => _struct_to_dict(cfg.solver),
        "output"       => _struct_to_dict(cfg.output),
    )
end

function _dict_to_struct(::Type{T}, d::AbstractDict) where {T}
    kwargs = Pair{Symbol,Any}[]
    allowed = Set(fieldnames(T))
    for (k, v) in d
        sk = Symbol(k)
        sk in allowed || error("Unknown config key `$k` in $(nameof(T))")
        ft = fieldtype(T, sk)
        val = if ft === Symbol
            Symbol(v)
        elseif ft === Vector{Float64}
            Float64.(v)
        elseif ft === Float64
            Float64(v)
        elseif ft === Int
            Int(v)
        elseif ft === Bool
            Bool(v)
        else
            convert(ft, v)
        end
        push!(kwargs, sk => val)
    end
    return T(; kwargs...)
end

function config_from_dict(d::AbstractDict)
    allowed_sections = Set(("mesh", "hydro", "radiation", "microphysics", "convection", "solver", "output"))
    for k in keys(d)
        k in allowed_sections || error("Unknown top-level config section `$k`")
    end
    cfg = TitanConfig(
        mesh         = haskey(d, "mesh")         ? _dict_to_struct(MeshConfig, d["mesh"])                 : MeshConfig(),
        hydro        = haskey(d, "hydro")        ? _dict_to_struct(HydroConfig, d["hydro"])               : HydroConfig(),
        radiation    = haskey(d, "radiation")    ? _dict_to_struct(RadiationConfig, d["radiation"])       : RadiationConfig(),
        microphysics = haskey(d, "microphysics") ? _dict_to_struct(MicrophysicsConfig, d["microphysics"]) : MicrophysicsConfig(),
        convection   = haskey(d, "convection")   ? _dict_to_struct(ConvectionConfig, d["convection"])     : ConvectionConfig(),
        solver       = haskey(d, "solver")       ? _dict_to_struct(SolverConfig, d["solver"])             : SolverConfig(),
        output       = haskey(d, "output")       ? _dict_to_struct(OutputConfig, d["output"])             : OutputConfig(),
    )
    return validate_config(cfg)
end

config_to_toml(cfg::TitanConfig) = sprint(io -> TOML.print(io, config_to_dict(cfg); sorted = true))
config_from_toml(s::AbstractString) = config_from_dict(TOML.parse(s))

function load_config(path::AbstractString)
    return config_from_dict(TOML.parsefile(path))
end

function save_config(path::AbstractString, cfg::TitanConfig)
    validate_config(cfg)
    open(path, "w") do io
        TOML.print(io, config_to_dict(cfg); sorted = true)
    end
    return path
end

function Base.:(==)(a::TitanConfig, b::TitanConfig)
    return a.mesh == b.mesh && a.hydro == b.hydro && a.radiation == b.radiation &&
           a.microphysics == b.microphysics && a.convection == b.convection &&
           a.solver == b.solver && a.output == b.output
end
Base.:(==)(a::RadiationConfig, b::RadiationConfig) =
    a.enabled == b.enabled && a.closure == b.closure && a.ngroups == b.ngroups && a.edges_ev == b.edges_ev &&
    a.transient_ir == b.transient_ir && a.ir_rings == b.ir_rings && a.reconstruct_ir == b.reconstruct_ir &&
    a.compensated_exchange == b.compensated_exchange &&
    a.matched_ir == b.matched_ir && a.t_cmb == b.t_cmb && a.outer_bc == b.outer_bc && a.slab_flux == b.slab_flux &&
    a.slab_tie == b.slab_tie && a.flux_tie_lo == b.flux_tie_lo &&
    a.flux_tie_hi == b.flux_tie_hi && a.lya_pressure == b.lya_pressure && a.compton == b.compton

export MeshConfig, HydroConfig, RadiationConfig, MicrophysicsConfig, ConvectionConfig,
       SolverConfig, OutputConfig, TitanConfig, validate_config,
       config_to_dict, config_from_dict, config_to_toml, config_from_toml,
       load_config, save_config

end # module Config
