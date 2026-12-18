# Evaluate chemistry in all the refined shells of a check_inner_collapse
# archive. One residual evaluation per state, with the original solver.
include("../scripts/cloud_hd_cycle.jl")

function inner_cycle(tables,root,out)
    ispath(out) && error("Choose a fresh output")
    pin = joinpath(root,"pin","prefix.sha256")
    names = readdir(joinpath(root,"ck"))
    steps = sort([parse(Int,m[1]) for name in names
                  for m in eachmatch(r"^ck_(\d+)\.h5$",name)])
    ref,cfg,bc = verified_replay_context(root,pin,steps)
    first(steps)==0 && length(steps)>1 || error("Missing anchor or samples")
    n = Dict(101=>36,137=>72)[ref.nz]
    replay_tables(tables,cfg)
    L = Experiment.check_layout(ref,cfg)
    for step in steps[2:end]
        st = archived_cloud_state(root,cfg,step)
        st.r==ref.r || error("Grid changed")
        (;w) = cloud_snapshot(st,cfg,bc,L)
        for i in 1:n
            row = shell_cycle(st,cfg,w,i)
            Experiment.append_row(out,(;shell=i,row...))
        end
    end
    verify_cloud_inputs(root,pin,steps)
end

length(ARGS)==3 || error("Expected TABLES SLICE OUTPUT.csv")
inner_cycle(ARGS...)
