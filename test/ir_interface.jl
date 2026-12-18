include("ir_schedule.jl")
include("ir_interface_kernel.jl")
include("chord_trial.jl")

# Chord-only refinement. The interface response is still computed on
# physical shell boundaries. Contributions within each piece propagate
# along the same characteristics in both directions.
function spatial_test(save,s,cfg,w,geo,χ,q,bath,limit)
    n = length(q)
    for k in (30,34), bins in (1,2,4,8,16,32,64,128)
        layout = ChordLayout(s.r,[min(k,32)<=i<=max(k,33) ? bins : 1 for i in 1:n])
        g = layout.disk
        ext = χ[layout.parent]
        function sweep(history,h,emit,fixed=nothing)
            raw = similar(history)
            fine = IR.field(g,raw)
            IR.advance!(fine,IR.field(g,history),g,ext,emit[layout.parent],h,0.;profile_bath=bath)
            data = similar(limit.trial)
            parent = collapse_chords(geo.disk,raw,layout,IR.field(geo.disk,data))
            parent.power_c .= fine.power_c[layout.faces]
            result = match_power(w,geo,cfg,bath,χ,h,data,parent;fixed)
            b = zeros(length(layout.parent)+1)
            b[layout.faces] .= result.b
            depth = [(ext[j]+inv(h))*g.length[g.offset[i]+j] for i in eachindex(g.turn)
                     for j in g.turn[i]:length(ext)]
            trial,forecast = apply_jumps(g,raw,fine.power_c,exp.(-depth),-expm1.(-depth)./depth,b)
            saved = similar(data)
            collapse_chords(geo.disk,trial,layout,IR.field(geo.disk,saved))
            err = maximum(abs(saved[l,d]-result.trial[l,d])/(bath+abs(saved[l,d]))
                          for l in axes(saved,1), d in 1:2)
            flux = C_LIGHT*forecast[layout.faces[33]]/w.Aθ[33]
            (;trial,flux,err)
        end
        gap = max(s.r[k]-s.r[33],s.r[33]-s.r[k+1])
        initial = sweep(zeros(length(g.length),4),2s.r[end]/eps(),q)
        for fixed in (false,true), p in (8,32,128), fraction in (1/8,2.), changed in (false,true)
            fixed && (k!=34 || fraction!=2. || p==8) && continue
            (bins>32 || p>32) && (k!=34 || fraction!=2. || p==8 || bins<16) && continue
            target = fixed ? limit.lab : nothing
            h = gap*fraction/p
            history = initial.trial
            emit = copy(q)
            changed && (emit[k]*=2)
            low = Inf
            flux = error = 0.
            for i in 1:p
                a = sweep(history,h*GAMMA/2,emit,target)
                tr = IR.extrapolate!(similar(history),history,a.trial,1.)
                old = IR.extrapolate!(similar(history),history,tr,B_BDF)
                z = sweep(old,h*C2,emit,target)
                history = z.trial
                flux = z.flux
                error = max(error,a.err,z.err)
                for field in (tr,history)
                    low = min(low,minimum((bath+field[l,d])+field[l,d+2] for l in axes(field,1),d in 1:2))
                end
            end
            save("space",(;k,bins,p,fraction,changed,h,flux,low,error,steady=initial.flux,
                            fixed,segments=length(g.length)))
        end
    end
end

# Reintegrate segment by segment, inserting jumps into the incoming
# intensity itself. This path does not use the response matrix, W or T.
function check_beams(g,history,h,bath,χ,q,b,trial)
    n = length(χ)
    defect = 0.
    incoming = Inf
    minimum_index = 0
    for i in eachindex(g.turn)
        t = g.turn[i]
        x = 0.
        for d in 1:2
            cells = d==1 ? (n:-1:t) : (t:1:n)
            for k in cells
                l = g.offset[i]+k
                x += d==1 ? -b[k+1] : k>t ? b[k] : 0.
                if bath+x<incoming
                    incoming,minimum_index = bath+x,k
                end
                L = g.length[l]
                ex,_,source,m,lo = IR.reconstructed_segment(x,history[l,d],history[l,d+2],
                                                            q[k]*L,χ[k]*L,L/h,bath)
                x = ex*x+source
                err = (trial[l,d]-m)+(trial[l,d+2]-lo)
                defect = max(defect,abs(err)/(bath+abs(m)))
            end
        end
    end
    (;incoming,minimum_index,segment_error=defect)
end

function transport(w,geo,cfg,bath,χ,q,history,h;fixed=nothing)
    g = geo.disk
    n = length(χ)
    raw = similar(history)
    dest = IR.field(g,raw)
    IR.advance!(dest,IR.field(g,history),g,χ,q,h,0.;profile_bath=bath)
    (;trial,predicted,lab,b,condition,pressure,mismatch,iterations,faces) =
        match_power(w,geo,cfg,bath,χ,h,raw,dest;fixed,audit=true)
    # Independently integrate the change over the actual saved means.
    change = zeros(n)
    for i in eachindex(g.turn), k in g.turn[i]:n
        l = g.offset[i]+k
        for d in 1:2
            delta = (trial[l,d]-history[l,d])+(trial[l,d+2]-history[l,d+2])
            change[k] += g.area[i]*g.length[l]*delta
        end
    end
    E = IR.moments!(IR.field(g,trial),g)
    defect = 0.
    for k in 1:n
        terms = (change[k]/h,g.volume[k]*χ[k]*E[k],-g.volume[k]*q[k],lab[k+1],-lab[k])
        scale = sum(abs,terms)
        if scale>0
            defect = max(defect,abs(sum(terms))/scale)
        end
    end
    low = minimum((bath+trial[l,d])+trial[l,d+2] for l in axes(raw,1), d in 1:2)
    flux = C_LIGHT*predicted[33]/w.Aθ[33]
    stats = (;flux,low,condition,defect,pressure,mismatch,iterations,active=length(faces),
             check_beams(g,history,h,bath,χ,q,b,trial)...)
    (;trial,raw,predicted,lab,b,stats)
end
function tests(lit,root,out,step)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    pin = joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc = verified_replay_context(root,pin,step:step+1)
    replay_tables(lit,cfg)
    s = archived_cloud_state(root,cfg,step)
    (;w,geo,χ,q,bath) = frozen_medium(s,cfg,bc)
    @assert bc.T_rad_outer==54.5 && geo.disk.rings==1
    dr = diff(s.r)
    run(history,h,ext=χ,emit=q;kw...) = transport(w,geo,cfg,bath,ext,emit,history,h;kw...)
    limit = run(s.ir_history,2s.r[end]/eps())
    mkdir(out)
    save(file,row) = Experiment.append_row(joinpath(out,file*".csv"),row)
    println((;step,limit.stats...))
    for k in eachindex(q)
        j = k+1
        save("steady",(;k,r=s.r[j],chi=χ[k],q=q[k],bath,raw_prediction=limit.predicted[j],
                       power=limit.lab[j],jump=limit.b[j],
                       tie=j>s.nz ? 1. : _face_tie(w,1,j,cfg.radiation),comoving=s.F[1,j]))
    end
    for h in (dr[32]/16,dr[32],16dr[32],(C_LIGHT*GAMMA*stop.dt ./ (2 .* (1,4,16,64,256)))...)
        a = run(limit.trial,h)
        change = maximum(abs.(a.trial[:,1:2].-limit.trial[:,1:2]))
        save("equilibrium",(;h,reference=limit.stats.flux,change,a.stats...))
    end
    original = copy(w.chi_m[1,:])
    for k in (34,30), depth in (8,32,128,512,2048,8192), factor in (0.5,2.)
        h = max(s.r[k]-s.r[33],s.r[33]-s.r[k+1])/depth
        base = run(s.ir_history,h)
        ext,emit = copy(χ),copy(q)
        ext[k] *= factor
        emit[k] *= factor
        w.chi_m[1,k] *= factor
        alt = run(s.ir_history,h,ext,emit)
        fixed = run(s.ir_history,h,ext,emit;fixed=base.lab)
        w.chi_m[1,k] = original[k]
        save("signals",(;k,depth,h,factor,base=base.stats.flux,
              delta=alt.stats.flux-base.stats.flux,frozen=fixed.stats.flux-base.stats.flux,alt.stats...))
    end
    # Fixed-duration pulse before one crossing and after arrival.
    # Double emission only. Keep all other coefficients unchanged.
    for k in (30,34), p in (1,2,4,8,16,32), fraction in (1/8,2.), changed in (false,true)
        gap = max(s.r[k]-s.r[33],s.r[33]-s.r[k+1])
        h = gap*fraction/p
        emit = copy(q)
        changed && (emit[k]*=2)
        history = limit.trial
        flux = 0.
        incoming = low = Inf
        defect = segment_error = 0.
        for _ in 1:p
            a = run(history,h*GAMMA/2,χ,emit)
            tr = IR.extrapolate!(similar(history),history,a.trial,1.)
            old = IR.extrapolate!(similar(history),history,tr,B_BDF)
            z = run(old,h*C2,χ,emit)
            history = z.trial
            flux = z.stats.flux
            incoming = min(incoming,a.stats.incoming,z.stats.incoming)
            low = min(low,z.stats.low,minimum((bath+tr[i,d])+tr[i,d+2] for i in axes(tr,1),d in 1:2))
            defect = max(defect,a.stats.defect,z.stats.defect)
            segment_error = max(segment_error,a.stats.segment_error,z.stats.segment_error)
        end
        save("pulse",(;k,p,fraction,changed,h,flux,incoming,low,defect,segment_error))
    end
    spatial_test(save,s,cfg,w,geo,χ,q,bath,limit)
    rad = cfg.radiation
    depth = w.dθ .* original .* dr
    for k in (0,33,34), factor in (1.,0.5,0.25,0.)
        cap = k==0 ? rad.flux_tie_lo : min(rad.flux_tie_lo,(2rad.flux_tie_lo-depth[k])/2)
        @assert cap>0
        scale = [iszero(d) ? 1. : min(1.,factor*cap/d) for d in depth]
        k>0 && (scale[k]=1.)
        w.chi_m[1,:] .= original .* scale
        ext,emit = χ .* scale,q .* scale
        for tau in (1/16,1.,16.), (seed,history) in ((:checkpoint,s.ir_history),(:steady,limit.trial))
            a = run(history,tau*dr[32],ext,emit)
            @assert a.stats.active==0 && a.trial==a.raw
            save("release",(;k,factor,tau,seed,a.stats...))
        end
    end
    w.chi_m[1,:] .= original
    verify_cloud_inputs(root,pin,step:step+1)
end

tests(ARGS[1:3]...,parse(Int,ARGS[4]))
