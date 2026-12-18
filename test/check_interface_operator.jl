# Compare all physical-face predictions and both words of each half-chord
# at the stored starting state. No acceptance threshold is changed.
include("ir_path_resolution.jl")
include("chord_trial.jl")
include("ir_interface_chords.jl")
include("ir_interface_factor.jl")
using HDF5: h5read
using ForwardDiff: derivative
using Titan.Residuals: _ir_face_power

function probe_paths(s,cfg,w,geo,χ,q,bath,dt,initial,bins)
    n = s.nz
    layout = ChordLayout(s.r,[30<=k<=34 ? bins : 1 for k in 1:n])
    stage = (;grid=geo,old=initial)
    h = C_LIGHT*dt
    g = layout.disk
    function sweep(x,sink=nothing)
        ext,emit = χ .+ zero(x),q .+ zero(x)
        ext[32] *= 1+x
        emit[33] *= 1+x
        ws = merge(w,(f_edd=similar(w.f_edd,typeof(x)),))
        power = refined_sweep(ws,stage,bath,dt,1.,ext,emit,sink,0.,cfg,layout)
        [power[33]*C_LIGHT/w.Aθ[33],ws.f_edd[1,32]]
    end
    sink = Dict{Symbol,Any}()
    before = copy(initial)
    ref = sweep(0.,sink)
    trial = copy(sink[:ir_trial])
    ad = derivative(sweep,0.)
    dx = cbrt(eps())
    fd = (sweep(dx).-sweep(-dx))./(2dx)
    @assert ref==sweep(0.) && trial==sink[:ir_trial] && initial==before
    match = sink[:ir_match]
    # Directly insert each change of incident intensity at the physical
    # face. Reintegrate in path order without using homogeneous W or T.
    jumps = zeros(length(layout.parent)+1)
    jumps[layout.faces] .= match.b
    change = zeros(n)
    low = Inf
    err = 0.
    for i in eachindex(g.turn)
        x = 0.
        t = g.turn[i]
        for d in 1:2
            cells = d==1 ? (length(g.volume):-1:t) : (t:1:length(g.volume))
            for j in cells
                x += d==1 ? -jumps[j+1] : j>t ? jumps[j] : 0.
                l = g.offset[i]+j
                k = layout.parent[j]
                L = g.length[l]
                low = min(low,bath+x,(bath+trial[l,d])+trial[l,d+2])
                ex,_,source,m,lo = IR.reconstructed_segment(x,initial[l,d],initial[l,d+2],
                                                            q[k]*L,χ[k]*L,L/h,bath)
                x = ex*x+source
                err = max(err,abs((trial[l,d]-m)+(trial[l,d+2]-lo))/(bath+abs(m)))
                change[k] += g.area[i]*L*((trial[l,d]-initial[l,d])+
                                           (trial[l,d+2]-initial[l,d+2]))
            end
        end
    end
    balance = 0.
    for k in eachindex(q)
        V = geo.disk.volume[k]
        terms = (change[k]/h,V*χ[k]*sink[:ir_sweep].energy[k],-V*q[k],match.lab[k+1],-match.lab[k])
        balance = max(balance,abs(sum(terms))/sum(abs,terms))
    end
    r = abs.((ad.-fd)./ad)
    (;bins,dt,flux=ref[1],pressure=ref[2],ad_flux=ad[1],fd_flux=fd[1],
      ad_pressure=ad[2],fd_pressure=fd[2],flux_error=r[1],pressure_error=r[2],balance,low,err)
end

function probe_factor(s,cfg,w,geo,χ,q,bath,dt)
    g = geo.disk
    n = s.nz
    h = C_LIGHT*dt
    wt = ones(n+1)
    for j in 2:n
        wt[j] = _face_tie(w,1,j,cfg.radiation)
    end
    scales = [C_LIGHT*s.E[1,min(j,n)] for j in 1:n+1]
    raw = similar(s.ir_history)
    dest = IR.field(g,raw)
    IR.advance!(dest,IR.field(g,s.ir_history),g,χ,q,h,0.;profile_bath=bath)
    base = match_power(w,geo,cfg,bath,χ,h,raw,dest)
    # At fixed material and pressure the jump solve is linear in the
    # laboratory targets. Reapply the full transport at perturbed targets.
    theta = 0.5
    active,D = flux_columns(g,χ,h,wt,w.Aθ,scales,theta)
    @assert base.faces==active
    worst = 0.
    for j in eachindex(active)
        target = copy(base.lab)
        face = active[j]
        target[face] += theta*w.Aθ[face]*scales[face]/C_LIGHT
        alt = match_power(w,geo,cfg,bath,χ,h,raw,dest;fixed=target)
        delta = wt .* (base.predicted .- alt.predicted)
        delta[end] *= C_LIGHT/w.Aθ[end]
        # Express rows in flux units and normalize each column by its
        # source flux. Only differences of the two predictions enter.
        difference = (delta .- D[:,j]) ./ scales[face]
        difference[2:n] .*= C_LIGHT ./ w.Aθ[2:n]
        worst = max(worst,maximum(abs,difference))
    end
    (;dt,active=length(active),worst)
end

function verify_interfaces(lit,root,dir)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    stop,cfg,bc = verified_replay_context(root,joinpath(root,"pin","prefix.sha256"),1396:1397)
    replay_tables(lit,cfg)
    s = archived_cloud_state(root,cfg,1396)
    (;w,geo,χ,q,bath) = frozen_medium(s,cfg,bc)
    reduced = (;w.dθ,w.rθ,w.rcθ,w.chi_m,w.dmθ,w.uθ,w.ur,w.Aθ,w.Eθ,w.Fθ,w.f_edd)
    out = joinpath(dir,"operator.csv")
    factor = joinpath(dir,"columns.csv")
    @assert !ispath(out) && !ispath(factor)
    for dt in (stop.dt,stop.dt*GAMMA/8,(s.r[33]-s.r[32])/C_LIGHT)
        for bins in (1,8,32)
            initial = bins==1 ? s.ir_history : h5read(joinpath(dir,string(bins),"initial.h5"),"state/ir_history")
            Experiment.append_row(out,probe_paths(s,cfg,reduced,geo,χ,q,bath,dt,initial,bins))
        end
        Experiment.append_row(factor,probe_factor(s,cfg,reduced,geo,χ,q,bath,dt))
    end
end

verify_interfaces(ARGS...)
