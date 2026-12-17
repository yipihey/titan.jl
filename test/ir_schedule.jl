# Prescribed sweeps from the last common state. Hold the material, the
# scattering source and the geometry fixed. No moment matching or gas solve.
include("exchange_ir_stationary.jl")
using LinearAlgebra: BLAS
using Titan.Residuals: _face_tie

function durations(folder,first,last,initial,cfg,target)
    s=initial
    times=Float64[]
    for step in first:last
        next,c=Titan.load_checkpoint(joinpath(folder,"bins-1","step-$step.h5"))
        @assert c==cfg && next.step==step && next.r==initial.r
        @assert Titan.State.clock_after(s.time,s.time_lo,next.dt)==(next.time,next.time_lo)
        push!(times,next.dt)
        s=next
    end
    @assert (s.time,s.time_lo)==(target.time,target.time_lo)
    times
end

function schedule_inputs(lit,root)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    dir=joinpath(root,"to270")
    window=joinpath(dir,"window")
    target,cfg,bc=verified_replay_context(window,joinpath(window,"pin/prefix.sha256"),244:270)
    replay_tables(lit,cfg)
    s,c=Titan.load_checkpoint(joinpath(dir,"direct/bins-1/step-246.h5"))
    m,mc=Titan.load_checkpoint(joinpath(root,"match270/bins-1/step-246.h5"))
    @assert c==mc==cfg && isequal(s,m) && s.step==246 && s.r==target.r
    medium=frozen_medium(s,cfg,bc)
    control=durations(joinpath(dir,"direct"),247,251,s,cfg,target)
    paired=durations(joinpath(root,"match270"),247,249,s,cfg,target)
    trial=durations(joinpath(dir,"both"),247,248,s,cfg,target)
    (;s,cfg,medium...,control,paired,trial)
end

function frozen_medium(s,cfg,bc)
    @assert cfg.mesh.mode==:eulerian && cfg.radiation.matched_ir && bc.rad_outer==:cmb
    L=Experiment.check_layout(s,cfg)
    old=build_old_stage(s,cfg)
    sink=_line_snapshot(s,old,cfg,bc,L,s.dt_next,1.,nothing)
    w=_resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
    @assert w.rθ==s.r && w.ur==w.uθ && w.Tθ==s.T && w.dθ==s.rho
    bath=sink[:ir_bath]
    χ,q=similar(s.rho),similar(s.rho)
    _ir_coefficients!(χ,q,w,bc,bath,true)
    @assert χ==sink[:ir_chi]
    geo=old.ir.grid
    (;w,geo,χ,q,bath)
end

function record_medium(s,cfg,out,w,geo,χ,q,bath)
    exact=steady_disk(geo.disk,χ,q)
    mkdir(out)
    for k in eachindex(χ)
        wt=k==s.nz ? 1. : _face_tie(w,1,k+1,cfg.radiation)
        Experiment.append_row(joinpath(out,"medium.csv"),(;k,r=s.r[k+1],chi=χ[k],q=q[k],bath,
            tie=wt,flux=s.F[1,k+1],steady=C_LIGHT*exact.power[k+1]/face_area(s.r[k+1],true)))
    end
    exact
end

function schedules(lit,root,out)
    (;s,cfg,w,geo,χ,q,bath,control,paired,trial)=schedule_inputs(lit,root)
    record_medium(s,cfg,out,w,geo,χ,q,bath)
    for (schedule,grid) in ((:direct,control),(:matched,paired),(:both,trial)),
        (method,sweep) in ((:constant,Rays.advance!),(:shape,shaped(bath))),
        bins in (1,2,4,8,16,32)
        h=s.ir_history
        field=nothing
        for dt in grid, _ in 1:bins
            h,field=frozen_step(geo,h,χ,q,dt/bins,sweep)
        end
        low=minimum((bath+h[i,d])+h[i,d+2] for i in axes(h,1),d in 1:2)
        for k in 1:s.nz
            inward,outward=hemispheres(geo.disk,h,k,bath)
            Experiment.append_row(joinpath(out,"history.csv"),(;schedule,method,bins,k,
                dt=last(grid)/bins,flux=C_LIGHT*field.power_c[k+1]/face_area(s.r[k+1],true),
                energy=bath+field.energy[k],inward,outward,low))
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && schedules(ARGS...)
