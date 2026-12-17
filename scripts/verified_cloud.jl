using Printf: @sprintf

# Keep reference loading outside stepping functions. A nested Julia
# function assigning to a caller's local state can overwrite the trial.
function archived_cloud_state(root,cfg,k)
    saved,c = Titan.load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",k)))
    c==cfg && saved.step==k || error("Unexpected cloud checkpoint at $k")
    saved
end

# Verify the pinned input interval before evaluating any saved state.
verify_cloud_inputs(root,manifest,first,last) = verify_cloud_inputs(root,manifest,first:last)
function verify_cloud_inputs(root,manifest,steps)
    !isempty(steps) && issorted(steps) && allunique(steps) || error("Expected increasing steps")
    hashes = Dict(file => sha for (sha,file) in split.(readlines(manifest)))
    function verify(file)
        Experiment.digest(joinpath(root,file)) == hashes[file] || error("Changed input: $file")
    end
    verify("config.toml")
    verify("boundary.toml")
    for step in steps
        verify(@sprintf("ck/ck_%09d.h5",step))
    end
    return hashes
end

function verified_replay_context(root,manifest,steps;exact_runtime=false)
    verify_cloud_inputs(root,manifest,steps)
    # A cloud_slice has no mutable writer state. Use its last requested
    # checkpoint for the grid check after verifying every requested digest.
    if !isfile(joinpath(root,"latest.toml")) && isfile(joinpath(root,"pin","prefix.sha256"))
        cfg = Titan.load_config(joinpath(root,"config.toml"))
        return archived_cloud_state(root,cfg,last(steps)),cfg,Experiment.read_boundary(joinpath(root,"boundary.toml"))
    end
    exact_runtime ? Experiment.restore(root;exact_runtime=true) : Experiment.restore(root)
end

# Trial solvers can change the heat flux. Recompute the endpoint residual
# without requiring an exact match to the original explorer heat profile.
trial_replay(observe,root,manifest,out,first,last,n) =
    trial_replay(observe,root,manifest,out,first:last,n)
function trial_replay(observe,root,manifest,out,steps,n;ir_snapshot=false)
    latest,cfg,bc = verified_replay_context(root,manifest,steps)
    L = Experiment.check_layout(latest,cfg)
    !isempty(steps) && all(i -> 1 <= i <= latest.step,steps) && 1 <= n < latest.nz && L.ng > 0 &&
        cfg.convection.enabled && cfg.mesh.regular_centre && cfg.mesh.mode === :eulerian ||
        error("Expected a committed, fixed-grid radiation and convection interval")
    mkdir(out)
    for step in steps
        s = archived_cloud_state(root,cfg,step)
        s.r == latest.r || error("Incompatible checkpoint grid")
        options = ir_snapshot ? (;ir_snapshot=true) : (;)
        old = Titan.Residuals.build_old_stage(s,cfg;options...)
        sink = Titan.Trbdf2._line_snapshot(s,old,cfg,bc,L,s.dt_next,1.,nothing)
        observe(s,cfg,bc,L,sink)
    end
end

function pinned_snapshots(observe,tables,root,pin,steps;replay=nothing)
    # The matched history branches at 34. Verify its parent and require
    # the independently pinned trial file at every requested step.
    replaying = !isnothing(replay)
    checked = replaying ? [34] : steps
    verify_cloud_inputs(root,pin,checked)
    latest,cfg,bc = Experiment.restore(root)
    if replaying
        trial,manifest = replay
        !isempty(steps) && issorted(steps) && allunique(steps) && first(steps)>only(checked) ||
            error("Expected increasing trial steps after the branch")
        hashes = Dict(file => sha for (sha,file) in split.(readlines(manifest)))
    end
    replay_tables(tables,cfg)
    L = Experiment.check_layout(latest,cfg)
    for step in steps
        s = if !replaying
            archived_cloud_state(root,cfg,step)
        else
            name = "trial-$step.h5"
            path = joinpath(trial,name)
            Experiment.digest(path)==hashes[name] || error("Different replay")
            st,c = load_checkpoint(path)
            c==cfg && st.step==step && st.r==latest.r || error("Different solver controls or grid")
            st
        end
        observe(s,cfg,bc,L)
    end
    verify_cloud_inputs(root,pin,checked)
end
