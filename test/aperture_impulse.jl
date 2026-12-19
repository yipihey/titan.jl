# Read both accepted TR-BDF2 stages without evolving or changing their states.
include("aperture_viscosity.jl")
using Titan.Gravity: add_gravity_work!

function read_stage(file,name,part,b,prev,cfg,bc,L,h,theta,faces,step)
    sink = _line_snapshot(b,prev,cfg,bc,L,h,theta,nothing)
    w = _resid_ws(Float64,b.nz,L.ng,L.ns,b.nnuc)
    @assert w.dmθ==sink[:dm] && w.rθ==b.r && w.uθ==w.ur
    R = zeros(length(sink[:residual]))
    add_gravity_work!(R,L,w.rθ,w.mθ,w.uθ,w.dmθ,w.dmdt,bc.ext_halo)
    for k in faces
        q = momentum_sample(k,b,prev,w,sink)
        j = k+1
        accel(p) = w.Aθ[j]*(p[k]-p[j])/q.eval_g
        comp = w.pθ[k]*(w.Aθ[k]*w.uθ[k]-w.Aθ[j]*w.uθ[j])
        Experiment.append_row(file,(;name,step,part,k,h,q...,gas=accel(w.pθ),turb=accel(w.Ptθ),
            visc_heat=-w.av_heat[k],compression=comp,correction=-R[(k-1)*L.neqn+L.it],
            rho=w.dθ[k],u=w.uθ[j],mass=w.dmθ[k],r=b.r[j]))
    end
    # Exercise the existing single-face sampler against the shared implementation.
    k = first(faces)
    sample = momentum_sample(k,b,prev,w,sink)
    @assert sample==convection_stage(b,prev,cfg,bc,L,h,theta;momentum_face=k).momentum
end

function read_impulse(lit,root,trials,file,step,faces)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && !ispath(file)
    pin = joinpath(root,"pin","prefix.sha256")
    stop,base,bc = verified_replay_context(root,pin,step-1:step)
    initial = archived_cloud_state(root,base,step-1)
    replay_tables(lit,root)
    L = Experiment.check_layout(initial,base)
    @assert base.mesh.mode===:eulerian && base.mesh.regular_centre && base.hydro.compatible_gravity_work
    @assert !isempty(faces) && 1<=first(faces)<=last(faces)<initial.nz
    for name in ("control","short","reference","half")
        dir = joinpath(trials,name)
        cfg = viscosity_settings(name,base)
        a = initial
        while _clock(a)<_clock(stop)
            i = a.step+1
            mid,c = load_checkpoint(joinpath(dir,"tr-$i.h5"))
            b,d = load_checkpoint(joinpath(dir,"trial-$i.h5"))
            @assert c==d==cfg && b.step==i && b.r==mid.r==a.r
            @assert _clock(b)==Titan.State.clock_after(_clock(a)...,b.dt)
            old = build_old_stage(a,cfg)
            hist = combine_bdf2_old(a,mid,cfg;bc,old_n=old)
            read_stage(file,name,1,mid,old,cfg,bc,L,GAMMA*b.dt,0.5,faces,i)
            read_stage(file,name,2,b,hist,cfg,bc,L,C2*b.dt,1.,faces,i)
            a=b
        end
        @assert _clock(a)==_clock(stop) && (name!="control" || isequal(a,stop))
        println("Verified ",name)
    end
    verify_cloud_inputs(root,pin,step-1:step)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    read_impulse(ARGS[1:4]...,parse(Int,ARGS[5]),parse(Int,ARGS[6]):parse(Int,ARGS[7]))
end
