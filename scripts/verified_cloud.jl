# Verify the pinned input interval before evaluating any saved state.
function verify_cloud_inputs(root,manifest,first,last)
    hashes = Dict(file => sha for (sha,file) in split.(readlines(manifest)))
    function verify(file)
        Experiment.digest(joinpath(root,file)) == hashes[file] || error("Changed input: $file")
    end
    verify("config.toml")
    verify("boundary.toml")
    for step in first:last
        verify(@sprintf("ck/ck_%09d.h5",step))
    end
end

# Trial solvers can change the heat flux. Recompute the endpoint residual
# without requiring an exact match to the original explorer heat profile.
function trial_replay(observe,root,manifest,out,first,last,n)
    latest,cfg,bc = Experiment.restore(root)
    L = Experiment.check_layout(latest,cfg)
    1 <= first <= last <= latest.step && 1 <= n < latest.nz && L.ng > 0 &&
        cfg.convection.enabled && cfg.mesh.regular_centre && cfg.mesh.mode === :eulerian ||
        error("Expected a committed, fixed-grid radiation and convection interval")
    verify_cloud_inputs(root,manifest,first,last)
    mkdir(out)
    for step in first:last
        s,c = load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",step)))
        c == cfg && s.step == step && s.r == latest.r || error("Incompatible checkpoint")
        sink = Titan.Trbdf2._line_snapshot(s,Titan.Residuals.build_old_stage(s,cfg),cfg,bc,L,s.dt_next,1.,nothing)
        observe(s,cfg,bc,L,sink)
    end
end
