# Independent stage readback. Measure the spatial correction separately
# from the TR-BDF2 binding history and the global energy audit.
include("formation_density.jl")
using Titan.Gravity: add_gravity_work!
using Titan.Residuals: _group_exchange, idx_E
using Titan.Constants: C_LIGHT
using Titan.MeshMotion: zone_volume

function stage_work(file,name,step,part,b,old,cfg,bc,L,h,θ,weight)
    sink = _line_snapshot(b,old,cfg,bc,L,h,θ,nothing)
    w = _resid_ws(Float64,b.nz,L.ng,L.ns,b.nnuc)
    @assert w.rθ==b.r && w.ur==w.uθ
    R = zeros(length(sink[:residual]))
    add_gravity_work!(R,L,w.rθ,w.mθ,w.uθ,w.dmθ,w.dmdt,bc.ext_halo)
    heat = -R[L.it:L.neqn:b.nz*L.neqn]
    compression(k) = w.pθ[k]*(w.Aθ[k]*w.uθ[k]-w.Aθ[k+1]*w.uθ[k+1])
    for j in 2:b.nz
        rho = inverse_area_trial[] ? inverse_area_density(w.dθ,w.rθ,w.uθ[j],j,b.nz) :
                                     vanleer_face(w.dθ,w.rθ,w.rcθ,w.uθ[j],j,b.nz)
        @assert w.dmdt[j]==w.Aθ[j]*w.uθ[j]*rho
    end
    for through in (34,b.nz)
        seconds = h*weight
        cells = 1:through
        gravity = seconds*sum(heat[cells])
        gross = seconds*sum(abs,heat[cells])
        pressure = seconds*sum(compression,cells)
        visc = -seconds*sum(w.av_heat[cells])
        Experiment.append_row(file,(;name,step,part,through,seconds,gravity,gross,pressure,visc))
    end
    # Reconstruct each continuum energy row without a held H2 field.
    # With coefficients fixed, c*kappa*dm is the derivative of absorption
    # power with respect to the stage radiation energy density.
    [begin
        residual = sink[:residual][(k-1)*L.neqn+idx_E(L,g)]
        absorption = C_LIGHT*w.kap_E[g,k]*w.dmθ[k]
        exchange = _group_exchange(w,old,g,k,θ,cfg.radiation.compensated_exchange)*w.dmθ[k]
        lines = w.Λ_line[g,k]*w.dVθ[k]
        (;name,step,part,k,g,thermal=sink[:rad_therm][k],seconds=weight*h,
          E=w.Eθ[g,k],absorption,exchange,lines,transport=residual-(exchange-lines),
          residual,work=weight*h*residual)
    end for g in 1:L.ng, k in 1:b.nz]
end

function radiation_peak(file,b,t,u)
    energy(k) = zone_volume(b.r[k],b.r[k+1],true)*sum(view(b.E,:,k))
    gross(k) = sum(abs(t[g,k].work)+abs(u[g,k].work) for g in axes(t,1))
    k = argmax(i->gross(i)/energy(i),1:b.nz)
    for stage in (t,u), g in axes(t,1)
        Experiment.append_row(file,(;stage[g,k]...,shell_energy=energy(k)))
    end
end

function compare_density(lit,root,trials,out,step)
    pin = joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc = verified_replay_context(root,pin,step-1:step)
    start = archived_cloud_state(root,cfg,step-1)
    replay_tables(lit,root)
    L = Experiment.check_layout(start,cfg)
    mkdir(out)
    states = Dict{String,typeof(stop)}()
    for name in ("control","area","half","reference")
        inverse_area_trial[] = name in ("area","half")
        a = start
        dir = joinpath(trials,name)
        while _clock(a)<_clock(stop)
            i = a.step+1
            mid,c = load_checkpoint(joinpath(dir,"tr-$i.h5"))
            b,d = load_checkpoint(joinpath(dir,"trial-$i.h5"))
            @assert c==d==cfg && b.step==i && b.r==a.r==mid.r
            @assert _clock(b)==Titan.State.clock_after(_clock(a)...,b.dt)
            prior = build_old_stage(a,cfg)
            hist = combine_bdf2_old(a,mid,cfg;bc,old_n=prior)
            path = joinpath(out,"stages.csv")
            t = stage_work(path,name,i,1,mid,prior,cfg,bc,L,GAMMA*b.dt,0.5,1+B_BDF)
            u = stage_work(path,name,i,2,b,hist,cfg,bc,L,C2*b.dt,1.,1.)
            radiation_peak(joinpath(out,"peaks.csv"),b,t,u)
            a = b
        end
        @assert _clock(a)==_clock(stop)
        states[name] = a
    end
    @assert isequal(states["control"],stop)
    for (base,trial) in (("control","area"),("reference","half"),
                        ("control","reference"),("area","half"))
        a,b = states[base],states[trial]
        for (field,x,y) in (("T",a.T,b.T),("rho",a.rho,b.rho),("u",a.u,b.u),
                            ("xH2",a.x_chem[I_H2,:],b.x_chem[I_H2,:]))
            delta = y.-x
            k = argmax(abs.(delta))
            Experiment.append_row(joinpath(out,"differences.csv"),
                (;base,trial,field,k,original=x[k],changed=y[k],peak=delta[k],first=delta[1]))
        end
    end
    verify_cloud_inputs(root,pin,step-1:step)
end

@assert Threads.nthreads()==BLAS.get_num_threads()==1
install_density()
Base.invokelatest(compare_density,ARGS[1:4]...,parse(Int,ARGS[5]))
