# Restart the prescribed Eulerian transport just before the flow changes sign.
include("ion_flow.jl")

include("ion_inventory_checkpoint.jl")

let (root,dir,mode)=ARGS
    N=4
    identity=identity_flow(root,N)
    if mode=="save"
        mkdir(dir)
        solution=flow_replay(root,joinpath(dir,"first"),N,295)
        save_flow(dir,identity,solution)
        @assert isequal(restore_flow(dir,identity),solution)
    elseif mode=="resume"
        restart=restore_flow(dir,identity)
        flow_replay(root,joinpath(dir,"last"),N,303;restart)
    else
        error("Expected save or resume")
    end
end
