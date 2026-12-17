# Endpoint chemistry only. Never interpret a combined thermal row as gas energy.
include("../scripts/cloud_energy.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/replay_tables.jl")
using Titan.PrimordialNet: I_H2
using LinearAlgebra: BLAS

function response(st,cfg,bc,L)
    (;w,sink)=cloud_snapshot(st,cfg,bc,L)
    @assert w.dθ==st.rho && w.Tθ==st.T && w.xθ[I_H2,1]==st.x_chem[I_H2,1]
    n=sink[:nH_tot][1]
    dx=w.dx_dt[I_H2,1]
    @assert n>0 && isfinite(dx) && dx==sink[:dxH2_dt][1]
    (;T=st.T[1],x=st.x_chem[I_H2,1],n,dx,net=0.5*n*dx)
end

function sample(lit,root,out,lo,hi)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    pin=joinpath(root,"pin","prefix.sha256")
    ref,cfg,bc=verified_replay_context(root,pin,lo:hi)
    replay_tables(lit,cfg)
    L=Experiment.check_layout(ref,cfg)
    mkdir(out)
    for step in lo:hi
        st=archived_cloud_state(root,cfg,step)
        for field in (:original,:T,:x), direction in (field==:original ? (0,) : (-1,1))
            trial=copy(st)
            if field==:T
                trial.T[1]=nextfloat(st.T[1],direction)
            elseif field==:x
                trial.x_chem[I_H2,1]=nextfloat(st.x_chem[I_H2,1],direction)
            end
            r=response(trial,cfg,bc,L)
            Experiment.append_row(joinpath(out,"samples.csv"),(;step,field,direction,st.dt,r...))
        end
        @assert isequal(st,archived_cloud_state(root,cfg,step))
    end
    verify_cloud_inputs(root,pin,lo,hi)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    sample(ARGS[1:3]...,parse.(Int,ARGS[4:5])...)
end
