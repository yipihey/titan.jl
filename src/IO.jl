"""
Self-describing single-file HDF5 checkpoint and snapshot I/O for Titan.jl v2.

Checkpoints store ONLY primary physical state (`SimState`), step-controller state,
and the exact TOML configuration — never scratch workspaces.
"""
module IO

using HDF5
using ..Config: TitanConfig, config_to_toml, config_from_toml, validate_config
using ..State: SimState, StepControllerState, ir_shape, energy_shape, check_ir_storage

using ..State: check_density_storage

const CHECKPOINT_FORMAT_VERSION = "titan-v2.4"

# HDF5 chunk indexes cost a few KiB per dataset. Leave small matrices
# contiguous below HDF5.jl's minimum target chunk size (12,000 bytes).
function write_population_or_history(group, name, data)
    if sizeof(data) < 12_000
        group[name] = data
    else
        group[name, shuffle=(), deflate=1] = data
    end
end

"""Write a self-describing HDF5 checkpoint containing primary state, controller, and TOML config."""
function save_checkpoint(path::AbstractString, state::SimState, cfg::TitanConfig)
    validate_config(cfg)
    check_ir_storage(state,cfg)
    check_density_storage(state,cfg)
    size(state.ir_history)==ir_shape(state.nz,cfg) && all(isfinite,state.ir_history) ||
        error("Invalid angular history")
    mkpath(dirname(abspath(path)))
    tmp = path * ".tmp"
    h5open(tmp, "w") do f
        attrs(f)["format_version"] = cfg.hydro.compensated_density ? CHECKPOINT_FORMAT_VERSION :
                                    cfg.radiation.compensated_exchange ? "titan-v2.3" : "titan-v2.2"
        attrs(f)["config_toml"]    = config_to_toml(cfg)

        g_meta = create_group(f, "meta")
        attrs(g_meta)["nz"]       = state.nz
        attrs(g_meta)["ngroups"]  = state.ngroups
        attrs(g_meta)["nspecies"] = state.nspecies
        attrs(g_meta)["nnuc"]     = state.nnuc
        attrs(g_meta)["nh2lev"]   = state.nh2lev
        attrs(g_meta)["step"]     = state.step
        attrs(g_meta)["time"]     = state.time
        attrs(g_meta)["time_lo"]  = state.time_lo
        attrs(g_meta)["dt"]       = state.dt
        attrs(g_meta)["dt_next"]  = state.dt_next

        g_st = create_group(f, "state")
        g_st["r"]   = state.r
        g_st["m"]   = state.m
        g_st["u"]   = state.u
        g_st["w"]   = state.w
        g_st["rho"] = state.rho
        cfg.hydro.compensated_density && (g_st["rho_lo"] = state.rho_lo)
        g_st["T"]   = state.T
        if state.ngroups > 0
            g_st["F"] = state.F
            g_st["E"] = state.E
        end
        if state.nspecies > 0
            g_st["x_chem"] = state.x_chem
        end
        if state.nnuc > 0
            write_population_or_history(g_st, "Y_nuc", state.Y_nuc)
        end
        if state.nh2lev > 0
            write_population_or_history(g_st, "h2_pops", state.h2_pops)
        end

        if cfg.radiation.transient_ir
            write_population_or_history(g_st, "ir_history", state.ir_history)
            if cfg.radiation.compensated_exchange
                g_st["E_lo"] = state.E_lo
            else
                g_st["ir_lo"] = vec(state.E_lo)
            end
        end

        g_ctrl = create_group(f, "controller")
        attrs(g_ctrl)["dt_prev"]          = state.ctrl.dt_prev
        attrs(g_ctrl)["err_prev"]         = state.ctrl.err_prev
        attrs(g_ctrl)["be_fallback_left"] = state.ctrl.be_fallback_left
        attrs(g_ctrl)["n_accept"]         = state.ctrl.n_accept
        attrs(g_ctrl)["n_reject_newton"]  = state.ctrl.n_reject_newton
        attrs(g_ctrl)["n_reject_err"]     = state.ctrl.n_reject_err
    end
    mv(tmp, path; force = true)
    return path
end

"""Read an HDF5 checkpoint and return `(state::SimState, cfg::TitanConfig)` bit-identically."""
function load_checkpoint(path::AbstractString)
    return h5open(path, "r") do f
        ver = read_attribute(f, "format_version")
        ver in ("titan-v2.0", "titan-v2.1", "titan-v2.2", "titan-v2.3", CHECKPOINT_FORMAT_VERSION) ||
            error("Unsupported checkpoint format `$ver` (expected `$CHECKPOINT_FORMAT_VERSION`)")
        cfg = try
            config_from_toml(read_attribute(f, "config_toml"))
        catch e
            e isa ErrorException && occursin(r"Unknown config key `av_(coeff|linear|zone_width)`", e.msg) &&
                error("Checkpoint `$path` was written before the tensor-AV port (old `av_coeff`/`av_linear`/`av_zone_width` keys); " *
                      "migrate it with `julia --project=. scripts/migrate_checkpoint_av.jl <in.h5> <out.h5>` (writes a new file).")
            rethrow()
        end

        g_meta = f["meta"]
        nz       = Int(read_attribute(g_meta, "nz"))
        ngroups  = Int(read_attribute(g_meta, "ngroups"))
        nspecies = Int(read_attribute(g_meta, "nspecies"))
        nnuc     = Int(read_attribute(g_meta, "nnuc"))
        nh2lev   = Int(read_attribute(g_meta, "nh2lev"))
        step     = Int(read_attribute(g_meta, "step"))
        time     = Float64(read_attribute(g_meta, "time"))
        # Older checkpoints define only the rounded time. Their earlier
        # rounding errors cannot be inferred from an individual state.
        time_lo = ver == "titan-v2.0" ? 0.0 : Float64(read_attribute(g_meta,"time_lo"))
        isfinite(time) && isfinite(time_lo) && time+time_lo == time ||
            error("Invalid checkpoint clock")
        dt       = Float64(read_attribute(g_meta, "dt"))
        dt_next  = Float64(read_attribute(g_meta, "dt_next"))

        g_st = f["state"]
        r   = Vector{Float64}(read(g_st["r"]))
        m   = Vector{Float64}(read(g_st["m"]))
        u   = Vector{Float64}(read(g_st["u"]))
        w   = Vector{Float64}(read(g_st["w"]))
        rho = Vector{Float64}(read(g_st["rho"]))
        density = cfg.hydro.compensated_density
        (ver==CHECKPOINT_FORMAT_VERSION)==density==haskey(g_st,"rho_lo") ||
            error("Density storage and checkpoint format disagree")
        rho_lo = density ? Vector{Float64}(read(g_st["rho_lo"])) : Float64[]
        T   = Vector{Float64}(read(g_st["T"]))
        F       = ngroups  > 0 ? Matrix{Float64}(read(g_st["F"]))       : zeros(Float64, 0, nz + 1)
        E       = ngroups  > 0 ? Matrix{Float64}(read(g_st["E"]))       : zeros(Float64, 0, nz)
        x_chem  = nspecies > 0 ? Matrix{Float64}(read(g_st["x_chem"]))  : zeros(Float64, 0, nz)
        Y_nuc   = nnuc     > 0 ? Matrix{Float64}(read(g_st["Y_nuc"]))   : zeros(Float64, 0, nz)
        h2_pops = nh2lev   > 0 ? Matrix{Float64}(read(g_st["h2_pops"])) : zeros(Float64, 0, nz)

        haskey(g_st,"ir_history")==cfg.radiation.transient_ir ||
            error("Angular history and configuration disagree")
        ir = cfg.radiation.transient_ir ? Matrix{Float64}(read(g_st["ir_history"])) : zeros(0,0)
        size(ir)==ir_shape(nz,cfg) && all(isfinite,ir) || error("Invalid angular history")
        # Older checkpoints advanced just E. No previous lost increments
        # can be inferred from the separate angular solution.
        wide = cfg.radiation.compensated_exchange
        wide == haskey(g_st,"E_lo") && (density || (ver=="titan-v2.3")==wide) ||
            error("Compensated exchange and checkpoint format disagree")
        has_lo = (density || ver=="titan-v2.2") && !wide && cfg.radiation.transient_ir
        haskey(g_st,"ir_lo")==has_lo || error("IR remainder and checkpoint format disagree")
        E_lo = if wide
            Matrix{Float64}(read(g_st["E_lo"]))
        elseif has_lo
            reshape(Vector{Float64}(read(g_st["ir_lo"])),1,nz)
        else
            zeros(energy_shape(nz,cfg))
        end

        g_ctrl = f["controller"]
        ctrl = StepControllerState(
            Float64(read_attribute(g_ctrl, "dt_prev")),
            Float64(read_attribute(g_ctrl, "err_prev")),
            Int(read_attribute(g_ctrl, "be_fallback_left")),
            Int(read_attribute(g_ctrl, "n_accept")),
            Int(read_attribute(g_ctrl, "n_reject_newton")),
            Int(read_attribute(g_ctrl, "n_reject_err")),
        )

        st = SimState(
            nz, ngroups, nspecies, nnuc, nh2lev,
            step, time, time_lo, dt, dt_next,
            r, m, u, F, w, rho, T, E, x_chem, Y_nuc, h2_pops,
            ir, E_lo, rho_lo, ctrl,
        )
        check_density_storage(st,cfg)
        check_ir_storage(st,cfg)
        return (st, cfg)
    end
end

export CHECKPOINT_FORMAT_VERSION, save_checkpoint, load_checkpoint

end # module IO
