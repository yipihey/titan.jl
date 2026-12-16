# Use every native cloud checkpoint retained directly in the reference
# legs through 200, then the same transition experiment as the hot audit.
include("compare_hydrogen_inventory.jl")
include("early_cloud_states.jl")

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==4 || error("Expected ROOT PIN SERIES NEW_DIR")
    study(ARGS[4],ARGS,0:235;driver=early)
end
