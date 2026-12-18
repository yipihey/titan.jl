# Re-evaluate both stages on a saved coupled interval, without changing the solution.
include("hot_background.jl")

function audit(lit,window,folder,output)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    a,cfg=Titan.load_checkpoint(joinpath(folder,"initial.h5"))
    @assert a.step==1042 && cfg.radiation.compensated_exchange
    root=joinpath(window,"cloud")
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    L=Experiment.check_layout(a,cfg)
    replay_tables(lit,cfg)
    target=Titan.State.clock_after(_clock(a)...,a.dt_next)
    while _clock(a)<target
        tr,c=Titan.load_checkpoint(joinpath(folder,"1","tr-only-$(a.step+1).h5"))
        b,d=Titan.load_checkpoint(joinpath(folder,"1","trial-$(a.step+1).h5"))
        @assert c==d==cfg && a.r==tr.r==b.r && _clock(a)<_clock(b)<=target
        p=cfg.radiation.ir_rings
        old=build_old_stage(a,cfg)
        mid=combine_bdf2_old(a,tr,cfg;bc,old_n=old)
        for (st,o,dt,θ,weight) in ((tr,old,GAMMA*b.dt,.5,1+B_BDF),(b,mid,C2*b.dt,1.,1.))
            function measure(sink,χ,emit)
                w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
                row=surface_row(sink,w,cfg,bc,L,1,b.step-1042,θ,weight*dt)
                bath=row.bath
                # Each stored direction has its own rounding remainder.
                least=minimum(((bath+st.ir_history[i,j])+st.ir_history[i,j+2])/bath
                              for j in 1:2 for i in axes(st.ir_history,1))
                @assert least>=0
                Experiment.append_row(joinpath(output,"boundary.csv"),(;p,least,row...))
            end
            rows=ir_forces(st,o,cfg,bc,L,dt,θ,1:43;moment_comparison=true,observe_rays=measure)
            for row in rows
                Experiment.append_row(joinpath(output,"faces.csv"),(;p,step=b.step,row...))
            end
        end
        a=b
    end
end

function main_budget(lit,window,out,folders...)
    mkdir(out)
    for folder in folders
        audit(lit,window,folder,out)
    end
end

main_budget(ARGS...)
