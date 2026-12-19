# Replay only backward Euler rows, for which both endpoints fully determine
# the transport and kinetic terms. Do not extrapolate a missing TR stage.
include("front_h2.jl")

function be_inventory(lit,root,out,k)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && !ispath(out)
    rows=split.(readlines(joinpath(root,"pin","solver.csv"))[2:end],',')
    steps=parse.(Int,first.(rows))
    span=first(steps)-1:last(steps)
    @assert steps==span[2:end] && all(r->r[4] in ("be","be_fallback"),rows)
    pin=joinpath(root,"pin","prefix.sha256")
    target,cfg,bc=verified_replay_context(root,pin,span)
    replay_tables(lit,cfg)
    L=Experiment.check_layout(target,cfg)
    @assert cfg.mesh.mode==:eulerian && cfg.convection.enabled && L.ns==6
    a=archived_cloud_state(root,cfg,first(span))
    for (step,row) in zip(steps,rows)
        b=archived_cloud_state(root,cfg,step)
        h=b.dt
        @assert h==parse(Float64,row[3]) && Titan.State.clock_after(a.time,a.time_lo,h)==(b.time,b.time_lo)
        old=build_old_stage(a,cfg)
        sink=_line_snapshot(b,old,cfg,bc,L,h,1.,nothing)
        w=_resid_ws(Float64,b.nz,L.ng,L.ns,b.nnuc)
        r=h2_stage_row(b,old,L,h,1.,k,sink)
        pair=neutral_pair(cfg,w,k,sink)
        rates=sink[:h2_sources][k]
        @assert w.xθ==b.x_chem && w.dmθ==w.dmn
        x=view(w.xθ,I_H2,:)
        face(j)=vanleer_face(x,w.rθ,w.rcθ,w.ur[j],j,b.nz)
        Experiment.append_row(out,(;step,r...,rates...,pair...,hp=b.x_chem[1,k],xhd=b.x_chem[6,k],
            inner=w.dmdt[k],outer=w.dmdt[k+1],left=face(k),right=face(k+1),xm=x[k-1],xp=x[k+1],
            mix_left=w.C_mix[k],mix_right=w.C_mix[k+1],eval_mass=w.dmθ[k]))
        a=b
    end
    verify_cloud_inputs(root,pin,span)
end

be_inventory(ARGS[1:3]...,parse(Int,ARGS[4]))
