# Compare both trajectories under both gas storage conventions at equal clocks.
# Run with the unmodified control solver, independently of the trial ledger.
include("graded_branch_energy.jl")

function crosscheck_storage(lit,root,control,trial,out)
    replay_tables(lit,root)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    checkpoint(i) = joinpath(root,"ck",@sprintf("ck_%09d.h5",i))
    a,ca = load_checkpoint(checkpoint(768))
    b,cb = load_checkpoint(checkpoint(769))
    ca==cb==cfg && a.step==768 && b.step==769 && a.r==b.r || error("Invalid reference")
    ispath(out) && error("Use a new result path")
    left = shell_energies(a,cfg,bc.ext_halo)
    for (label,folder) in (("control",control),("trial",trial)), n in (1,2)
        st,c = load_checkpoint(joinpath(folder,"bins-$n.h5"))
        c==cfg && st.step==768+n && st.r==a.r && refinement_clock(st)==refinement_clock(b) ||
            error("Incompatible step or clock")
        label=="control" && n==1 && !isequal(b,st) && error("Wrong control")
        right = shell_energies(st,cfg,bc.ext_halo)
        # Both forms use the same unrounded mass. Restore the composition
        # offset separately at each endpoint before differencing.
        function energy(z,split)
            u = split ? z.offset + z.v : BigFloat(z.e)
            z.mass*u + z.kinetic + z.turbulent + z.gravity + z.radiation
        end
        change(split,span) = sum(energy(right[k],split)-energy(left[k],split) for k in span)
        allzones = eachindex(left)
        outer = (length(left)-9):length(left)
        ordinary = change(false,allzones)
        restored = change(true,allzones)
        Experiment.append_row(out,(;label,bins=n,ordinary=Float64(ordinary),restored=Float64(restored),
            correction=Float64(restored-ordinary),
            outer_correction=Float64(change(true,outer)-change(false,outer))))
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    setprecision(256) do
        crosscheck_storage(ARGS...)
    end
end
