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
