# Offline attribution of stage fluxes. Every hypothetical sweep uses
# the accepted material and moment inputs. No candidate feeds back.
include("hot_background.jl")
include("ir_projection_record.jl")
using Titan.Residuals: _match_ir!
import Titan.TimeRays as Rays

# The initial projection was recorded before step acceptance. Its digest
# ties it to this endpoint. Later stages are available before projection.
function undo_seed(projected,p,g,bath)
    @assert size(projected)==(length(g.length),4)
    out = copy(projected)
    for i in eachindex(g.turn), k in g.turn[i]:length(g.volume), d in 1:2
        idx = g.offset[i]+k
        v,lo = out[idx,d],out[idx,d+2]
        part = (p.shift[k]/p.mean[k])*((bath+v)+lo)
        out[idx,d],out[idx,d+2] = Rays._store(v,lo-part)
    end
    out
end

# Extrapolate the unprojected TR mean to its endpoint and then to
# the BDF history, exactly as for the projected mean in the solver.
function bdf_input(initial,mean)
    mid = Rays.extrapolate!(similar(initial),initial,mean,1.)
    Rays.extrapolate!(similar(initial),initial,mid,B_BDF)
end

function experiment(sink,old,cfg,w,chi,q,edge,h,history)
    geo = old.ir.grid
    disk = geo.disk
    bath = sink[:ir_bath]
    f = view(w.f_edd,1,:)
    saved = copy(f)
    function sweep(input,length_cm;reference=bath,incident=bath)
        # With zero reference, restore the physical intensity and
        # emissivity. The incoming hemisphere is identical by default.
        source = q
        if iszero(reference)
            input = copy(input)
            for i in axes(input,1), d in 1:2
                v,r = Rays._store(input[i,d],bath)
                input[i,d],input[i,d+2] = Rays._store(v,r+input[i,d+2])
            end
            source = q .+ chi .* bath
        end
        buffer = similar(input)
        out = Rays.field(disk,buffer)
        exits = similar(out.outward)
        Rays.advance!(out,Rays.field(disk,input),disk,chi,source,length_cm,
                      incident-reference;exits,profile_bath=reference)
        raw = copy(out.power_c)
        Rays.factors!(f,geo,out,reference)
        match = _match_ir!(w,geo,out,exits,reference,length_cm,chi,edge,cfg)
        @assert match.valid
        (;power=out.power_c,buffer,raw,gains=match.gains)
    end
    try
        full = sweep(old.ir.old,h)
        @assert full.power==sink[:ir_power_c] && full.gains==sink[:ir_match].gains && f==saved
        p = (shift=sink[:ir_shift],mean=bath .+ sink[:ir_sweep].energy)
        restored = undo_seed(sink[:ir_trial],p,disk,bath)
        inverse_error = maximum(abs((restored[i,d]-full.buffer[i,d])+
            (restored[i,d+2]-full.buffer[i,d+2]))/(bath+abs(full.buffer[i,d]))
            for i in axes(restored,1), d in 1:2)
        unshifted = sweep(history,h)
        absolute = sweep(old.ir.old,h;reference=0.)
        dark = sweep(old.ir.old,h;incident=0.)
        # Keep all earlier angular history except the named shell.
        isolated = copy(old.ir.old)
        for i in eachindex(disk.turn)
            disk.turn[i]<=32 || break
            k = disk.offset[i]+32
            isolated[k,:] .= history[k,:]
        end
        shell32 = sweep(isolated,h)
        # Finite stationary limit. No half chord has time depth above
        # one binary64 spacing. Check the result after doubling again.
        long = w.rθ[end]/eps()
        steady = sweep(old.ir.old,long)
        longer = sweep(old.ir.old,2long)
        half = sweep(old.ir.old,h/2)
        half_clean = sweep(history,h/2)
        (;full,unshifted,shell32,steady,longer,half,half_clean,inverse_error,absolute,dark)
    finally
        copyto!(f,saved)
    end
end

function probe(out,name,s,old,cfg,bc,L,step,j,dt,theta,weight,past,parts,seq;observe=nothing)
    rad = cfg.radiation
    @assert rad.transient_ir && rad.reconstruct_ir && rad.matched_ir
    t = bc.T_rad_outer
    dip = (4/3)*Titan.Constants.A_RAD*t^4*
        planck_dB_group_fracs!(zeros(L.ng),t,L.ng,rad.edges_ev)[1]
    result = nothing
    info = nothing
    prior = nothing
    function rays(sink,chi,q)
        w = _resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
        bath = sink[:ir_bath]
        edge = dip-(4/3)*bath
        @assert edge==0 && sink[:ir_match].valid && chi==sink[:ir_chi]
        prior = past isa ProjectionRecord ? undo_seed(old.ir.old,past,old.ir.grid.disk,bath) : past
        result = experiment(sink,old,cfg,w,chi,q,edge,C_LIGHT*theta*dt,prior)
        isnothing(observe) || observe(old.ir,prior,chi,q,result)
        surface = surface_row(sink,w,cfg,bc,L,parts,seq,theta,dt*weight)
        absolute = C_LIGHT*result.absolute.power[end]/surface.A
        dark = C_LIGHT*result.dark.power[end]/surface.A
        Experiment.append_row(out*".surface.csv",(;surface...,inverse_error=result.inverse_error,
                                                  absolute,dark))
        info = (;shift=sink[:ir_shift],raw=sink[:ir_excess],bath)
    end
    rows = ir_forces(s,old,cfg,bc,L,dt,theta,1:40;moment_comparison=true,observe_rays=rays)
    for r in rows[25:39]
        face = r.face+1
        k = face-1
        area = face_area(s.r[face],true)
        scale = C_LIGHT/area
        asflux(x) = x.power[face]*scale
        # Move the coefficient of the actual comoving flux to the left
        # of the weighted face equation. Keep the inertia fixed here.
        tau = r.mass*r.opacity/area
        response = (1-r.weight)*tau+r.weight
        @assert response>0 && isfinite(response)
        p = (;name,step,j,seconds=dt*weight,face,r_cm=s.r[face],u=r.u,
              depth=r.pair,tie=r.weight,tau,comoving=r.comoving,endpoint=s.F[1,face],
              lab=r.transported,angular=r.lab,raw=result.full.raw[face]*scale,
              stationary=asflux(result.steady),longer=asflux(result.longer),
              absolute=asflux(result.absolute),dark=asflux(result.dark),
              unshifted=asflux(result.unshifted),without32=asflux(result.shell32),
              half=asflux(result.half),half_unshifted=asflux(result.half_clean),
              gradient=scale*r.mass*r.gradient,inertia=scale*r.mass*r.inertia,
              residual=r.residual,shift=info.shift[k],mean=r.stored,
              before=info.bath+info.raw[k],gain=result.full.gains[face])
        Experiment.append_row(out,p)
    end
    j==1 ? bdf_input(prior,result.full.buffer) : result.full.buffer
end

function probe_step(out,name,prev,mid,last,cfg,bc,L,parts,seq,clean;observer=nothing)
    @assert prev.r==mid.r==last.r && last.step==prev.step+1
    @assert _clock(last)==Titan.State.clock_after(_clock(prev)...,last.dt)
    old = build_old_stage(prev,cfg)
    hist = combine_bdf2_old(prev,mid,cfg;bc,old_n=old)
    function stage(s,o,j,dt,theta,weight,prior)
        observe = isnothing(observer) ? nothing : observer(j,dt)
        probe(out,name,s,o,cfg,bc,L,last.step,j,dt,theta,weight,prior,parts,seq;observe)
    end
    input = stage(mid,old,1,GAMMA*last.dt,0.5,1+B_BDF,clean)
    stage(last,hist,2,C2*last.dt,1.,1.,input)
end

function probe_paths(lit,root,stages,seed,out,start,finish)
    window = joinpath(root,"window")
    pin = joinpath(window,"pin","prefix.sha256")
    stop,cfg,bc = verified_replay_context(window,pin,start:finish)
    replay_tables(lit,cfg)
    file = joinpath(window,@sprintf("ck/ck_%09d.h5",start))
    initial = archived_cloud_state(window,cfg,start)
    L = Experiment.check_layout(initial,cfg)
    @assert !ispath(out) && !ispath(out*".surface.csv")
    for (name,parts) in (("adaptive",2),("grid2",4),("grid4",8))
        prev = initial
        clean = read_projection(seed,initial,file)
        for seq in 1:parts
            step = start+seq
            mid,c = load_checkpoint(joinpath(stages,name,"tr-$step.h5"))
            last,d = load_checkpoint(joinpath(root,name,"trial-$step.h5"))
            @assert c==d==cfg && last.step==step
            clean = probe_step(out,name,prev,mid,last,cfg,bc,L,parts,seq,clean)
            prev = last
        end
        @assert _clock(prev)==_clock(stop)
    end
    verify_cloud_inputs(window,pin,start:finish)
end

if abspath(PROGRAM_FILE)==@__FILE__
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    probe_paths(ARGS[1:5]...,parse.(Int,ARGS[6:7])...)
end
