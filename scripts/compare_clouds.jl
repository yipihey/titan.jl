# Matched physical-time audit of alternative solvers on the same gas cloud.
# julia --project=. scripts/compare_clouds.jl [--reference-step=N | --at-time=SECONDS] [--vary-reservoir] [--vary-initial=F,h2_pops,rho | --refine-time | --vary-diffusion] NEW_DIR REFERENCE EXPERIMENT [...]
include("h2_interval.jl")
using Titan.Constants: A_RAD

# All undeclared initial fields must agree exactly, including the mass
# coordinate and mesh. Keep every measured difference in physical units.
function initial_changes(a,b,fields)
    typeof(a) == typeof(b) || error("Different state layouts")
    allunique(fields) && all(k->k in (:F,:h2_pops,:rho),fields) ||
        error("Expected unique fields from F, h2_pops and rho")
    for name in fieldnames(typeof(a))
        name in fields && continue
        isequal(getfield(a,name),getfield(b,name)) || error("Initial $name differs")
    end
    map(fields) do field
        x,y = getfield(a,field),getfield(b,field)
        size(x) == size(y) && all(isfinite,x) && all(isfinite,y) && !isempty(x) ||
            error("Invalid $field data")
        δ = abs.(x .- y)
        if field == :rho
            all(>(0),x) && all(>(0),y) || error("Nonpositive initial density")
        end
        (;field=string(field),max_abs=maximum(δ),max_column_L1=maximum(sum(δ;dims=1)),
          changed=count(!iszero,δ),max_relative_rho=field == :rho ? maximum(δ ./ x) : missing)
    end
end

function initial_difference(a,b,field)
    changes = initial_changes(a,b,isnothing(field) ? Symbol[] : [field])
    isempty(changes) ? nothing : only(changes)
end

# An inflow revision changes both the gas it supplies and the energy
# budget. Hold the velocity, radiation bath, halo and all other data fixed.
function check_reservoir(reference,trial)
    a,b = Experiment.boundary_dict(reference),Experiment.boundary_dict(trial)
    for d in (a,b)
        d["outer_kind"] == "inflow" && d["u_outer"] < 0 || error("Expected inflow")
        for key in ("rho_outer","T_outer")
            0 < pop!(d,key) < Inf || error("Invalid reservoir $key")
        end
    end
    isequal(a,b) || error("Other boundary or halo data differ")
    nothing
end

function same_controls(a,b,variation)
    variation === nothing && return a == b
    # Compare all controls except the single setting selected for the trial.
    x,y = Titan.Config.config_to_dict(a),Titan.Config.config_to_dict(b)
    if variation === :time
        r,s = pop!(x["solver"],"dterr_rtol"),pop!(y["solver"],"dterr_rtol")
        return 0 < s < r && x == y
    elseif variation === :diffusion
        r,s = pop!(x["convection"],"alpha_t"),pop!(y["convection"],"alpha_t")
        return 0 <= r < Inf && 0 <= s < Inf && s != r && x == y
    end
    error("Unknown control variation")
end

function matched_clouds(out,dirs;through=nothing,at_time=nothing,vary=Symbol[],variation=nothing,vary_reservoir=false)
    length(dirs) >= 2 || error("Supply a reference and at least one comparison")
    variation !== nothing && (!isempty(vary) || vary_reservoir) && error("Change only one control at a time")
    snapshots = cloud_snapshots(dirs,through,at_time)
    runs = profiles.(dirs,snapshots)
    ref = first(runs)
    reference_bc = read(joinpath(first(dirs),"boundary.toml"))
    bc = Experiment.read_boundary(joinpath(first(dirs),"boundary.toml"))
    initial = map(eachindex(runs)) do i
        dir,run = dirs[i],runs[i]
        same_controls(ref.cfg,run.cfg,i == 1 ? nothing : variation) ||
            error("Different physical or numerical controls at $dir")
        path = joinpath(dir,"boundary.toml")
        if vary_reservoir
            check_reservoir(bc,Experiment.read_boundary(path))
        else
            read(path) == reference_bc || error("Different boundary at $dir")
        end
        run.final.s.time == ref.final.s.time || error("Different elapsed time at $dir")
        run.final.s.r == ref.final.s.r || error("Different final grid at $dir")
        initial_changes(ref.initial.s,run.initial.s,vary)
    end
    # Use the independent energy reduction and radial overlay, then examine
    # changes in the group radiation field and material response against the first run.
    mkdir(out)
    a = ref.final.s
    bc.rad_outer === :cmb && bc.T_rad_outer > 0 || error("Expected an incident blackbody")
    background = A_RAD*bc.T_rad_outer^4
    area = 4π*a.r[end]^2
    for (dir,run,changes,snapshot) in zip(dirs,runs,initial,snapshots)
        for change in changes
            Experiment.append_row(joinpath(out,"initial.csv"),(;run=basename(dir),change...))
        end
        interval(dir,out,snapshot)
        b = run.final.s
        if vary_reservoir
            reservoir = Experiment.read_boundary(joinpath(dir,"boundary.toml"))
            mdot = -area*reservoir.rho_outer*reservoir.u_outer
            Experiment.append_row(joinpath(out,"reservoir.csv"),(;run=basename(dir),
                reservoir.T_outer,reservoir.rho_outer,reservoir.u_outer,mdot_g_s=mdot,
                supplied_g=mdot*b.time,net_mass_change_g=b.m[end]-run.initial.s.m[end]))
        end
        d = distances(ref.final,run.final)
        delta(x,y) = maximum(abs,x .- y)
        # The comparison uses the radiation energy summed over all groups.
        E = vec(sum(b.E;dims=1))
        # Express the constant advected background energy separately. This
        # is only one component of the radiative flux in the energy ledger.
        advected_erg = area*bc.u_outer*background*b.time
        row = (;run=basename(dir),t_s=b.time,advected_erg,
               min_E_over_bg=minimum(E)/background,max_E_over_bg=maximum(E)/background,
               comoving_L_outer_erg_s=area*sum(b.F[:,end]),
               max_abs_dT_K=delta(b.T,a.T),max_abs_du_cm_s=delta(b.u,a.u),
               max_abs_dH2=delta(b.x_chem[Titan.PrimordialNet.I_H2,:],a.x_chem[Titan.PrimordialNet.I_H2,:]),
               max_abs_dpops=delta(b.h2_pops,a.h2_pops),
               d.rho_volume,d.T_mass,d.loss_volume)
        if variation === :time
            row = (;row...,dterr_rtol=run.cfg.solver.dterr_rtol)
        elseif variation === :diffusion
            row = (;row...,alpha_t=run.cfg.convection.alpha_t,max_abs_dw_cm_s=delta(b.w,a.w))
        end
        Experiment.append_row(joinpath(out,"differences.csv"),row)
        println(row)
    end
end
function cloud_cli(args)
    vary_reservoir = false
    through,at_time = nothing,nothing
    variation = nothing
    vary = Symbol[]
    while !isempty(args) && startswith(first(args),"--")
        flag = popfirst!(args)
        if startswith(flag,"--reference-step=") || startswith(flag,"--at-time=")
            isnothing(through) && isnothing(at_time) || error("Choose only one epoch option")
            through,at_time = epoch_selection(flag)
        elseif flag == "--vary-reservoir" && !vary_reservoir
            vary_reservoir = true
        elseif startswith(flag,"--vary-initial=") && isempty(vary)
            vary = Symbol.(split(last(split(flag,'=';limit=2)),','))
        elseif flag in ("--refine-time","--vary-diffusion") && isnothing(variation)
            variation = flag == "--refine-time" ? :time : :diffusion
        else
            error("Unknown or conflicting option $flag")
        end
    end
    length(args) >= 3 || error("Supply NEW_DIR REFERENCE EXPERIMENT [...]")
    matched_clouds(first(args),args[2:end];through,at_time,vary,variation,vary_reservoir)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    cloud_cli(copy(ARGS))
end
