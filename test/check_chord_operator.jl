# Prescribed angular response at the start of a coupled trial. Recover
# every outgoing subsegment from face gains independently of the
# half-chord mean difference used by the process-local solver.
include("ir_path_resolution.jl")
include("chord_trial.jl")
using HDF5: h5read
using ForwardDiff: derivative, Dual
using Titan.MultigroupRad: planck_dB_group_fracs!
using Titan.Constants: A_RAD
using Titan.Residuals: _ir_face_power

function measure_buffers(response,stage,layout,x)
    saved=copy(stage.old)
    scratch=chord_buffers(stage,layout,typeof(x))
    for z in (x,x+cbrt(eps()),x)
        # === checks the bits of both value and derivative.
        @assert all(response(z) .=== response(z,nothing,scratch))
    end
    fresh=@allocated for _ in 1:5
        response(x)
    end
    reused=@allocated for _ in 1:5
        response(x,nothing,scratch)
    end
    @assert isequal(saved,stage.old)
    (;fresh=fresh/5,reused=reused/5)
end

function angular_check(w,geo,bath,χ,q,edge,cfg,initial,layout,dt,name,bench)
    g=geo.disk
    fine=layout.disk
    stage=(;grid=geo,old=initial)
    h=C_LIGHT*dt
    # Differentiate the coupled face flux and pressure factor with
    # respect to a relative source and opacity perturbation. Only the
    # inputs in the two shells next to face 33 are varied.
    function response(x,sink=nothing,scratch=nothing,full=false)
        ext=χ .+ zero(x)
        src=q .+ zero(x)
        ext[32]*=1+x
        src[33]*=1+x
        work=merge(w,(f_edd=similar(w.f_edd,typeof(x)),))
        power=chord_sweep(work,stage,bath,dt,1.,ext,src,sink,edge,cfg,layout,scratch)
        full && return vcat(power,view(work.f_edd,1,:))
        [power[33]*C_LIGHT/w.Aθ[33],work.f_edd[1,32]]
    end
    function all_faces(x,sink=nothing,scratch=nothing)
        response(x,sink,scratch,true)
    end
    for (kind,x) in (("primal",0.),("dual",Dual{Nothing}(0.,1.)))
        cost=measure_buffers(all_faces,stage,layout,x)
        Experiment.append_row(bench,(;name,dt,kind,cost...))
    end
    sink=Dict{Symbol,Any}()
    y=response(0.,sink)
    ad=derivative(response,0.)
    δ=cbrt(eps())
    fd=(response(δ)-response(-δ))/(2δ)
    m=sink[:ir_match]
    @assert m.valid
    out=sink[:ir_sweep]
    trial=sink[:ir_trial]
    pre=copy(trial)
    # Rebuild targets from the moment data, using the new pressure
    # factors. Fully constrained faces take the ray prediction.
    f=view(w.f_edd,1,:)
    Rays.factors!(f,geo,out,bath)
    lab=copy(out.power_c)
    for j in 2:length(χ)
        wt=_face_tie(w,1,j,cfg.radiation)
        wt==1 && continue
        lab[j]=_ir_face_power(w,j,f[j],wt,edge)
    end
    match_pieces!(sink,h,layout)
    sink[:ir_excess]=copy(out.energy)
    shift=Rays.split_streaming!(out,g,χ,h,lab,bath,m.increments)
    @assert !isnothing(shift)
    sink[:ir_shift]=shift
    project_pieces!(sink,g,layout)
    raw=Rays.field(fine,similar(initial))
    exits=similar(raw.outward)
    Rays.advance!(raw,Rays.field(fine,initial),fine,χ[layout.parent],q[layout.parent],h,0.;
                  exits,profile_bath=bath)
    @assert pre==hcat(raw.inward,raw.outward,raw.in_lo,raw.out_lo)
    volume=zeros(length(χ))
    change=similar(volume)
    fill!(change,0.)
    worst=0.
    low=Inf
    for i in eachindex(g.turn)
        correction=0.
        for k in g.turn[i]:length(χ)
            id=g.offset[i]+k
            span=layout.pieces[id]
            if k>g.turn[i]
                incoming=exits[first(span)-1]+bath
                correction=m.gains[k]*(incoming+correction)-incoming
            end
            for t in span
                depth=(χ[k]+inv(h))*fine.length[t]
                avg=-expm1(-depth)/depth
                for d in 1:2
                    expected=((bath+pre[t,d])+pre[t,d+2])+(d==2 ? correction*avg : 0.)
                    expected*=1+shift[k]/(sink[:ir_excess][k]+bath)
                    actual=(bath+trial[t,d])+trial[t,d+2]
                    low=min(low,actual)
                    scale=max(bath,abs(expected),abs(sink[:ir_excess][k]))
                    worst=max(worst,abs(actual-expected)/scale)
                    weight=g.area[i]*fine.length[t]
                    volume[k]+=weight*(trial[t,d]+trial[t,d+2])
                    change[k]+=weight*((trial[t,d]-initial[t,d])+(trial[t,d+2]-initial[t,d+2]))
                end
                correction*=exp(-depth)
            end
        end
    end
    defect=0.
    for k in eachindex(χ)
        storage=change[k]/h
        absorption=χ[k]*volume[k]
        emission=q[k]*g.volume[k]
        scale=abs(storage)+abs(absorption)+abs(emission)+abs(lab[k])+abs(lab[k+1])
        gap=storage+(lab[k+1]-lab[k])+absorption-emission
        scale==0 ? (@assert gap==0) : (defect=max(defect,abs(gap)/scale))
    end
    (;dt,flux=y[1],pressure_factor=y[2],flux_ad=ad[1],flux_fd=fd[1],
     pressure_ad=ad[2],pressure_fd=fd[2],worst,defect,low)
end

function check_operator(lit,root,dir,path,bench)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1 && !ispath(path) && !ispath(bench)
    stop,cfg,bc=verified_replay_context(root,joinpath(root,"pin","prefix.sha256"),1396:1397)
    replay_tables(lit,cfg)
    s=archived_cloud_state(root,cfg,1396)
    (;w,geo,χ,q,bath)=frozen_medium(s,cfg,bc)
    reduced=(;w.dθ,w.rθ,w.rcθ,w.chi_m,w.dmθ,w.uθ,w.ur,w.Aθ,w.Eθ,w.Fθ,w.f_edd)
    ng=cfg.radiation.ngroups
    T=cfg.radiation.t_cmb
    dip=planck_dB_group_fracs!(zeros(ng),T,ng,cfg.radiation.edges_ev)
    edge=(4/3)*A_RAD*T^4*dip[1]-(4/3)*bath
    for (name,bins) in (("control",1),("shape",8),("flat",8))
        initial=h5read(joinpath(dir,name,"initial.h5"),"state/ir_history")
        layout=ChordLayout(s.r,[30<=k<=34 ? bins : 1 for k in 1:s.nz])
        for dt in (stop.dt*GAMMA/2,stop.dt*GAMMA/8,(s.r[33]-s.r[32])/C_LIGHT)
            result=angular_check(reduced,geo,bath,χ,q,edge,cfg,initial,layout,dt,name,bench)
            Experiment.append_row(path,(;name,result...))
        end
    end
end
check_operator(ARGS...)
