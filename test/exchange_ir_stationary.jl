# Freeze Run 93 immediately before the exchange retry. No gas solve or
# correction to match a radiation moment during these prescribed sweeps.
include("../scripts/ir_history_fit.jl")

function hemispheres(g,h,k,bath)
    n = length(g.volume)
    a = b = bath/2
    idx = k
    for i in 1:k
        weight = g.area[i]*g.length[idx]/g.volume[k]
        a += weight*(h[idx,1]+h[idx,3])
        b += weight*(h[idx,2]+h[idx,4])
        idx += n-i
    end
    a,b
end

function interval(out,s,geo,χ,q,bath,exact,duration,method,sweep)
    for steps in (1,2,4,8,16,32), (initial,h0) in
            ((:stationary,exact.history),(:checkpoint,s.ir_history))
        dt = duration/steps
        h = h0
        for step in 1:steps
            h,field = frozen_step(geo,h,χ,q,dt,sweep)
            min_ray = minimum((bath+h[i,d])+h[i,d+2] for i in axes(h,1), d in 1:2)
            for k in 32:35
                inward,outward = hemispheres(geo.disk,h,k,bath)
                e = bath+field.energy[k]
                @assert isapprox(inward+outward,e;rtol=32eps(Float64))
                j = k+1  # physical face k is Julia index k+1
                scale = C_LIGHT/face_area(s.r[j],true)
                Experiment.append_row(out,(;method,initial,steps,step,dt,k,
                    flux=scale*field.power_c[j],stationary_flux=scale*exact.power[j],
                    e,inward,outward,min_ray))
            end
        end
    end
end

function experiment(root,lit,out)
    pin = joinpath(root,"pin/prefix.sha256")
    last,cfg,bc = verified_replay_context(root,pin,194:196)
    replay_tables(lit,cfg)
    s = archived_cloud_state(root,cfg,194)
    mid = archived_cloud_state(root,cfg,195)
    @assert last.r==mid.r==s.r && last.dt==mid.dt && s.dt_next==2mid.dt
    L = Experiment.check_layout(s,cfg)
    # The diagnostic sweep exposes the bath and opacities. Discard its
    # trial intensities and always start the experiment from h0 above.
    old = build_old_stage(s,cfg)
    sink = _line_snapshot(s,old,cfg,bc,L,s.dt_next,1.,nothing)
    w = _resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
    @assert w.rθ==s.r && w.ur==w.uθ && bc.rad_outer==:cmb && w.Tθ==s.T && w.dθ==s.rho
    bath = sink[:ir_bath]
    χ,q = similar(s.rho),similar(s.rho)
    _ir_coefficients!(χ,q,w,bc,bath,true)
    @assert χ == sink[:ir_chi]
    geo = old.ir.grid
    exact = steady_disk(geo.disk,χ,q)
    mkdir(out)
    for k in eachindex(χ)
        inward,outward = hemispheres(geo.disk,exact.history,k,bath)
        Experiment.append_row(joinpath(out,"medium.csv"),(;k,r=s.r[k+1],chi=χ[k],q=q[k],
            bath,inward,outward,defect=exact.defect))
    end
    for (method,sweep) in ((:constant,Rays.advance!),(:shape,shaped(bath)),
                           (:fit,(args...)->fit_sweep!(args...,bath)))
        interval(joinpath(out,"history.csv"),s,geo,χ,q,bath,exact,s.dt_next,method,sweep)
    end
    verify_cloud_inputs(root,pin,194:196)
end

abspath(PROGRAM_FILE)==(@__FILE__) && experiment(ARGS...)
