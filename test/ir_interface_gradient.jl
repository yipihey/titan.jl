# Exercise the interface derivative with simultaneous opacity, emissivity,
# comoving flux and gas velocity perturbations, at fixed angular history.
include("ir_schedule.jl")
include("ir_interface_kernel.jl")
using ForwardDiff: derivative

function directional(w,geo,cfg,bath,χ,q,history,h,x)
    S = typeof(x)
    # Use an isolated typed view of exactly the fields read by IRPower.
    trial = (;f_edd=zeros(S,size(w.f_edd)),rθ=w.rθ,rcθ=w.rcθ,Aθ=w.Aθ,
             dθ=w.dθ,dmθ=w.dmθ,Eθ=w.Eθ,chi_m=copy(w.chi_m).*one(x),
             Fθ=copy(w.Fθ).*one(x),uθ=w.uθ.*one(x),ur=w.ur.*one(x))
    ext = χ .* one(x)
    emit = q .* one(x)
    for k in 29:34
        ext[k] *= 1+x*sin(k)
        trial.chi_m[1,k] *= 1+x*sin(k)
        emit[k] *= 1+x*cos(k)
        trial.Fθ[1,k] *= 1-x*sin(k)
        trial.uθ[k] *= 1-x*cos(k)
        trial.ur[k] = trial.uθ[k]
    end
    raw = similar(history,S)
    g = geo.disk
    dest = IR.field(g,raw)
    IR.advance!(dest,IR.field(g,history),g,ext,emit,h,0.;profile_bath=bath)
    z = match_power(trial,geo,cfg,bath,ext,h,raw,dest)
    # Scale power by projected area for a local energy density.
    vcat(4 .* z.predicted[28:38] ./ w.Aθ[28:38],z.b[28:38],
         trial.f_edd[1,28:38],IR.moments!(IR.field(g,z.trial),g)[28:38])
end

function test_gradient(lit,root,out,step)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    pin = joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc = verified_replay_context(root,pin,step:step+1)
    replay_tables(lit,cfg)
    s = archived_cloud_state(root,cfg,step)
    (;w,geo,χ,q,bath) = frozen_medium(s,cfg,bc)
    dr = s.r[33]-s.r[32]
    @assert !ispath(out)
    for h in (dr/16,dr,C_LIGHT*GAMMA*stop.dt/2)
        f(x) = directional(w,geo,cfg,bath,χ,q,s.ir_history,h,x)
        tangent = derivative(f,0.)
        for dx in cbrt(eps()).*(4.,2.,1.,0.5)
            fd = (f(dx) .- f(-dx)) ./ (2dx)
            for (i,name) in enumerate((:power,:jump,:pressure,:mean))
                span = (i-1)*11+1:i*11
                scale = maximum(abs,tangent[span])
                error = maximum(abs,fd[span] .- tangent[span])
                Experiment.append_row(out,(;step,h,dx,name,scale,error,relative=error/scale))
            end
        end
    end
end

test_gradient(ARGS[1:3]...,parse(Int,ARGS[4]))
