# Reconstruct the actual H₂ quadrature at saved endpoints only.
# Nothing here evaluates a rate or changes a transfer input.
using Titan
include("experiment.jl")
include("verified_cloud.jl")

function line_grids(root,pin,out,lo,hi)
    ispath(out) && error("Choose a new output file")
    verify_cloud_inputs(root,pin,lo,hi)
    _,cfg,bc = Experiment.restore(root)
    cfg.microphysics.include_h2_ali || error("Expected explicit H₂ transfer")
    bc.inner_kind === :wall || error("Expected a closed centre")
    # Default of solve_h2_ali! on the archived Run 65 branch.
    samples = 2
    rows = NamedTuple[]
    for step in lo:hi
        st = archived_cloud_state(root,cfg,step)
        # Match _transfer_inputs at the origin, preserving the checkpoint.
        u = copy(st.u)
        u[1] = 0.0
        grid = Titan.H2Lines._grid(st.T,u,samples)
        cold,other = partialsortperm(st.T,1:2)
        w = grid.widths
        # The zero-velocity bin has unit multiplicity also on the
        # symmetric half grid. Its weight gives the spacing directly.
        span,dv = last(grid.v),first(grid.weights)
        push!(rows,(;step,zone=cold,T_min=st.T[cold],second_zone=other,T_second=st.T[other],
            T_max=maximum(st.T),u_max=maximum(abs,u),span,
            width_min=w[cold],dv,bins=length(grid.v)))
    end
    verify_cloud_inputs(root,pin,lo,hi)
    for row in rows
        Experiment.append_row(out,row)
    end
end

length(ARGS)==5 || error("Expected RUN PIN OUTPUT FIRST LAST")
line_grids(ARGS[1:3]...,parse.(Int,ARGS[4:5])...)
