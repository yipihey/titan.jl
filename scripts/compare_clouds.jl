# Matched physical-time audit of alternative solvers on one unchanged cloud.
# julia --project=. scripts/compare_clouds.jl NEW_DIR REFERENCE EXPERIMENT [...]
include("h2_interval.jl")
using Titan.Constants: A_RAD

function matched_clouds(out,dirs)
    length(dirs) >= 2 || error("Supply a reference and at least one comparison")
    runs = profiles.(dirs)
    ref = first(runs)
    reference_bc = read(joinpath(first(dirs),"boundary.toml"))
    for (dir,run) in zip(dirs,runs)
        run.cfg == ref.cfg && read(joinpath(dir,"boundary.toml")) == reference_bc ||
            error("Different physical or numerical controls at $dir")
        isequal(run.initial.s,ref.initial.s) || error("Different step-zero state at $dir")
        run.final.s.time == ref.final.s.time || error("Different elapsed time at $dir")
        run.final.s.r == ref.final.s.r || error("Different final grid at $dir")
    end
    # Use the independent energy reduction and radial overlay, then examine
    # changes in the group radiation field and material response against the first run.
    mkdir(out)
    a = ref.final.s
    bc = Experiment.read_boundary(joinpath(first(dirs),"boundary.toml"))
    bc.rad_outer === :cmb && bc.T_rad_outer > 0 || error("Expected an incident blackbody")
    background = A_RAD*bc.T_rad_outer^4
    area = 4π*a.r[end]^2
    for (dir,run) in zip(dirs,runs)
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
        Experiment.append_row(joinpath(out,"differences.csv"),row)
        println(row)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && matched_clouds(first(ARGS),ARGS[2:end])
