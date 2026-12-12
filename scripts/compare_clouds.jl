# Matched physical-time audit of alternative solvers on the same gas cloud.
# julia --project=. scripts/compare_clouds.jl [--vary-initial=F|h2_pops | --refine-time] NEW_DIR REFERENCE EXPERIMENT [...]
include("h2_interval.jl")
using Titan.Constants: A_RAD

# Exact equality by default. In a fresh-start experiment only the declared
# calculated field may differ. Record the actual difference before comparing
# the final solution. Never change a loaded state to make it match.
function initial_difference(a,b,field)
    if field === nothing
        isequal(a,b) || error("Different step-zero state")
        return nothing
    end
    field in (:F,:h2_pops) || error("Expected F or h2_pops")
    for name in fieldnames(typeof(a))
        name == field && continue
        isequal(getfield(a,name),getfield(b,name)) || error("Initial $name differs")
    end
    x,y = getfield(a,field),getfield(b,field)
    size(x) == size(y) && all(isfinite,x) && all(isfinite,y) && !isempty(x) ||
        error("Invalid $field data")
    δ = abs.(x .- y)
    (;field=string(field),max_abs=maximum(δ),max_column_L1=maximum(sum(δ;dims=1)))
end

function same_controls(a,b,refine_time)
    refine_time || return a == b
    # Compare complete configurations after removing only the declared
    # controller setting. Leave all loaded states and controls untouched.
    x,y = Titan.Config.config_to_dict(a),Titan.Config.config_to_dict(b)
    r,s = pop!(x["solver"],"dterr_rtol"),pop!(y["solver"],"dterr_rtol")
    0 < s < r && x == y
end

function matched_clouds(out,dirs;vary=nothing,refine_time=false)
    length(dirs) >= 2 || error("Supply a reference and at least one comparison")
    refine_time && !isnothing(vary) && error("Change only one control at a time")
    runs = profiles.(dirs)
    ref = first(runs)
    reference_bc = read(joinpath(first(dirs),"boundary.toml"))
    initial = map(eachindex(runs)) do i
        dir,run = dirs[i],runs[i]
        same_controls(ref.cfg,run.cfg,refine_time && i != 1) &&
            read(joinpath(dir,"boundary.toml")) == reference_bc ||
            error("Different physical or numerical controls at $dir")
        run.final.s.time == ref.final.s.time || error("Different elapsed time at $dir")
        run.final.s.r == ref.final.s.r || error("Different final grid at $dir")
        initial_difference(ref.initial.s,run.initial.s,vary)
    end
    # Use the independent energy reduction and radial overlay, then examine
    # changes in the group radiation field and material response against the first run.
    mkdir(out)
    a = ref.final.s
    bc = Experiment.read_boundary(joinpath(first(dirs),"boundary.toml"))
    bc.rad_outer === :cmb && bc.T_rad_outer > 0 || error("Expected an incident blackbody")
    background = A_RAD*bc.T_rad_outer^4
    area = 4π*a.r[end]^2
    for (dir,run,change) in zip(dirs,runs,initial)
        if change !== nothing
            Experiment.append_row(joinpath(out,"initial.csv"),(;run=basename(dir),change...))
        end
        interval(dir,out)
        b = run.final.s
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
        if refine_time
            row = (;row...,dterr_rtol=run.cfg.solver.dterr_rtol)
        end
        Experiment.append_row(joinpath(out,"differences.csv"),row)
        println(row)
    end
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    refine_time = first(ARGS) == "--refine-time"
    refine_time && popfirst!(ARGS)
    varied = startswith(first(ARGS),"--vary-initial=") ? Symbol(split(popfirst!(ARGS),'=';limit=2)[2]) : nothing
    matched_clouds(first(ARGS),ARGS[2:end];vary=varied,refine_time)
end
