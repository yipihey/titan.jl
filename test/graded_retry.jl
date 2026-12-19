# Compare a solver checkout on the four original backward Euler clocks.
# Report all resulting steps and inspect each internal material evaluation.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
using LinearAlgebra: BLAS
using Titan.Residuals: _doh_from_yp_yd, graded_face, idx_x
using Titan.Trbdf2: _line_snapshot, combine_bdf2_old, GAMMA, C2

function inventory(x,y,k)
    1-x[1,k]-x[2,k]-_doh_from_yp_yd(y[1,k],y[2,k])*x[6,k]
end

function audit_stage(dir,st,old,cfg,bc,L,h,theta,step,stage,k)
    sink=_line_snapshot(st,old,cfg,bc,L,h,theta,nothing)
    w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    x=view(w.xθ,I_H2,:)
    function face(j)
        graded_face(x,w.rθ,w.rcθ,w.ur[j],j,st.nz)
    end
    low,zone=findmin([inventory(st.x_chem,st.Y_nuc,i) for i in 1:st.nz])
    free=inventory(st.x_chem,st.Y_nuc,k)
    fraction=w.xn[I_H2,k]
    storage=(w.dmn[k]*fraction-old.dm[k]*old.x_chem[I_H2,k])/h
    adv=w.dmdt[k]*face(k)-w.dmdt[k+1]*face(k+1)
    mix=-w.C_mix[k]*(x[k]-x[k-1])+w.C_mix[k+1]*(x[k+1]-x[k])
    chem=w.dmθ[k]*w.dx_dt[I_H2,k]
    res=sink[:residual][(k-1)*L.neqn+idx_x(L,I_H2)]
    @assert storage-adv-mix-chem==res
    @assert all(j->min(x[j-1],x[j])<=face(j)<=max(x[j-1],x[j]),2:st.nz)
    Experiment.append_row(joinpath(dir,"audit.csv"),(;step,stage,h,theta,k,zone,low,free,
        T=st.T[k],fraction,hd=st.x_chem[6,k],left=face(k),right=face(k+1),
        legacy=vanleer_face(x,w.rθ,w.rcθ,w.ur[k+1],k+1,st.nz),
        storage,adv,mix,chem,res,scaled=res*h/w.dmn[k]))
end

function replay(lit,root,out,first,last,k,counts)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && first<last
    pin=joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc=verified_replay_context(root,pin,first:last)
    @assert cfg.mesh.mode==:eulerian && cfg.microphysics.include_deuterium
    mkdir(out)
    for n in counts
        @assert n in (0,1,2,4)
        dir=mkdir(joinpath(out,n==0 ? "adaptive" : "n$n"))
        st=archived_cloud_state(root,cfg,first)
        prev=Ref(copy(st))
        goals=typeof(_clock(st))[]
        if n==0
            # Preserve the controller's first proposal. The only target is
            # the end of the window, beyond this proposal.
            @assert Titan.State.clock_after(_clock(st)...,st.dt_next)<_clock(stop)
            push!(goals,_clock(stop))
        else
            for i in first+1:last
                b=archived_cloud_state(root,cfg,i)
                for _ in 1:n
                    start=isempty(goals) ? _clock(st) : goals[end]
                    push!(goals,Titan.State.clock_after(start...,b.dt/n))
                end
                @assert goals[end]==_clock(b)
            end
        end
        function capture(tr,b,L,lines,res,budget)
            old=build_old_stage(prev[],cfg)
            if res.mode==:trbdf2
                audit_stage(dir,tr,old,cfg,bc,L,GAMMA*b.dt,0.5,b.step,:midpoint,k)
                hist=combine_bdf2_old(prev[],tr,cfg;bc,old_n=old)
                audit_stage(dir,b,hist,cfg,bc,L,C2*b.dt,1.,b.step,:endpoint,k)
            else
                audit_stage(dir,b,old,cfg,bc,L,b.dt,1.,b.step,:be,k)
            end
            prev[]=copy(b)
        end
        advance_window(lit,root,dir,st,cfg,bc,goals,_->false;allow_be=true,observe_stage=capture)
        @assert _clock(st)==_clock(stop)
    end
    verify_cloud_inputs(root,pin,first:last)
end

replay(ARGS[1:3]...,parse.(Int,ARGS[4:6])...,parse.(Int,ARGS[7:end]))
