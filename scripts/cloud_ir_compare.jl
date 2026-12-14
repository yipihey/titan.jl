# Compare an independent interval with its exact-clock control. A
# subdivided interval has endpoint diagnostics but no single TR stage.
include("cloud_ir_stages.jl")
using Titan.Constants: A_RAD
using Titan.MultigroupRad: planck_group_fracs!
import Titan.TimeRays as Rays

function incident_bath(st,cfg)
    A_RAD*cfg.radiation.t_cmb^4*planck_group_fracs!(
        zeros(st.ngroups),cfg.radiation.t_cmb,st.ngroups,cfg.radiation.edges_ev)[1]
end

function minimum_intensities(out,step,state,st,cfg,h)
    grid = Rays.disk(st.r)
    bath = incident_bath(st,cfg)
    min_mean = bath+minimum(Rays.moments!(Rays.field(grid,h),grid))
    min_intensity = minimum((bath+h[i,j])+h[i,j+2] for i in axes(h,1),j in 1:2)
    Experiment.append_row(joinpath(out,"intensities.csv"),(;step,state,min_mean,min_intensity))
end

function gap(st,cfg)
    grid = Rays.disk(st.r)
    bath = incident_bath(st,cfg)
    excess = Rays.moments!(Rays.field(grid,st.ir_history),grid)
    err = (st.E[1,:] .- bath) .- excess
    hasproperty(st,:ir_lo) && (err .+= st.ir_lo)
    peak,zone = findmax(abs,err./st.E[1,:])
    weighted = sum(abs,grid.volume.*err)/sum(grid.volume.*st.E[1,:])
    (;peak,zone,weighted)
end

function compare_trial(lit,root,pin,trial,out,steps)
    inputs = sort!(unique(vcat(steps.-1,steps)))
    verify_cloud_inputs(root,pin,inputs)
    meta = Experiment.TOML.parsefile(joinpath(trial,"trial.toml"))
    meta["prefix_sha256"]==Experiment.digest(pin) && issubset(steps,meta["steps"]) &&
        meta["assembly_sha256"]==Experiment.digest(joinpath(pkgdir(Titan),"src/hydro/ResidualAssembly.jl")) ||
        error("Trial and assembly do not match")
    latest,cfg,bc = Experiment.restore(root)
    L = Experiment.check_layout(latest,cfg)
    replay_tables(lit,cfg)
    mkdir(out)
    for step in steps
        before = archived_cloud_state(root,cfg,step-1)
        ref = archived_cloud_state(root,cfg,step)
        dir = joinpath(trial,string(step))
        st,d = load_checkpoint(joinpath(dir,"bins-1.h5"))
        d==cfg && st.step>=ref.step && _clock(st)==_clock(ref) &&
            before.r==ref.r==st.r || error("Unmatched interval")
        if st.step==ref.step
            stage,c = load_checkpoint(joinpath(dir,"tr-stage-only.h5"))
            c==cfg && stage.r==st.r && st.dt==ref.dt || error("Unmatched stage")
            # Both terms include the same bath. Interpolate the saved
            # departures at the physical midpoint, never the BDF history.
            minimum_intensities(out,step,:midpoint,st,cfg,(before.ir_history+stage.ir_history)/2)
            minimum_intensities(out,step,:tr_end,st,cfg,stage.ir_history)
            old_n = build_old_stage(before,cfg)
            old_s = combine_bdf2_old(before,stage,cfg;bc,old_n)
            for (point,s,old,part,θ) in ((:tr,stage,old_n,GAMMA,0.5),(:bdf,st,old_s,C2,1.))
                rows = ir_forces(s,old,cfg,bc,L,part*st.dt,θ,1:st.nz-1;moment_comparison=true)
                for data in rows
                    Experiment.append_row(joinpath(out,"faces.csv"),(;step,point,data...))
                end
            end
        end
        minimum_intensities(out,step,:end,st,cfg,st.ir_history)
        for (model,state) in ((:initial,before),(:control,ref),(:trial,st))
            s = Titan.StellarDiagnostics.surfaces(state,cfg)
            old = build_old_stage(state,cfg;ir_snapshot=true)
            sink = _line_snapshot(state,old,cfg,bc,L,state.dt_next,1.,nothing)
            a = sink[:momentum]
            row = (;step,model,accepted=state.step-before.step,state.time,state.time_lo,T=state.T[1],rho=state.rho[1],
                   rad1=a.radiation[1],rad13=a.radiation[13],grav1=a.gravity[1],grav13=a.gravity[13],
                   u1=state.u[2],u13=state.u[14],s.has_protostar,s.M_surface,
                   s.M_hydrostatic,gap(state,cfg)...)
            Experiment.append_row(joinpath(out,"storage.csv"),row)
        end
    end
    verify_cloud_inputs(root,pin,inputs)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    compare_trial(ARGS[1:5]...,parse.(Int,ARGS[6:end]))
end
