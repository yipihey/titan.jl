# Local diagnostic snapshots of held-field solves for offline residual
# checks. These scratch files are Julia-version specific, never restarts.
using Serialization
include("cloud_lw_rows.jl")

function lw_exits(body)
    replace(exit_hooks(body),"Main.record_exit("=>"Main.record_lw_exit(")
end

function record_lw_exit(st,L,it,dt,theta,residual,scale,weight,norm,cap,branch)
    record_exit(st,L,it,dt,theta,residual,scale,weight,norm,cap,branch)
    path=joinpath(dirname(tracefile[]),"weights.csv")
    for (eq,n) in ((idx_E(L,3),st.nz),(idx_F(L,3),st.nz+1)), k in 1:n
        i=(k-1)*L.neqn+eq
        Experiment.append_row(path,(;step=st.step+1,solve=solve_number[],it,eq,k,
            row=residual[i],scale=scale[i],weight=weight[i],norm,cap))
    end
end

function capture_lw(st,sink,L,cfg,dt,theta,old,grid)
    record_lw(st,sink,L,cfg,dt,theta,old)
    dir=dirname(tracefile[])
    solve=solve_number[]
    angular=sink[:characteristics].old
    rows=sink[:residual]
    serialize(joinpath(dir,"stage-$solve.jls"),(;st,old,grid,dt,theta,rows,angular,dt1=runtime[].dt1))
end
