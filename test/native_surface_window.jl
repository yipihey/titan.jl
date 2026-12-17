# Subdivide each recorded free step without restarting between output times.
# Run in the pinned solver project with the verified cloud_slice and original tables.
include("../scripts/cloud_surface.jl")
include("../scripts/cloud_refinement.jl")
using Titan.Trbdf2: H2Coupling, advance_step!, check_h2_mode, _line_snapshot
using Titan.Residuals: build_old_stage
using Titan.NewtonKrylov: NKWorkspace
using Titan.EnergyLedger: check_trbdf2_energy
using LinearAlgebra: BLAS

function record_surface(out,st,cfg,bc,L,n)
    old = build_old_stage(st,cfg;ir_snapshot=true)
    sink = _line_snapshot(st,old,cfg,bc,L,st.dt_next,1.,nothing)
    surf = surfaces(st,cfg)
    surface_rows(out,st,cfg,L,sink,surf,n)
    Experiment.append_row(joinpath(out,"diagnostics.csv"),
        (;step=st.step,time_s=st.time,time_lo_s=st.time_lo,nz=st.nz,surf...,
          has_protostar=Int(surf.has_protostar)))
end

function record_stage_powers(dir,st,L,lines,res)
    Experiment.append_row(joinpath(dir,"radiation_budget.csv"),
                          Experiment.radiation_budget(st,L,lines,res))
    # Preserve the accepted power residuals before the next step reuses
    # the line workspace. No extra radiation or chemistry solve is needed.
    file=joinpath(dir,"powers.csv")
    first=!isfile(file)
    open(file,"a") do io
        first && println(io,"step,shell,group,tr_erg_s,bdf_erg_s")
        for k in 1:st.nz, g in 1:L.ng
            i=(k-1)*L.neqn+Titan.Residuals.idx_E(L,g)
            println(io,st.step,',',k,',',g,',',lines.midpoint_rows[i],',',lines.endpoint_rows[i])
        end
    end
end

function refine_window(lit,root,out,start,stop,n,bins;control=true,final_only=false,
                       replay=nothing,radiation_budget=false,observe_step=nothing)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    @assert 0<=start<stop && first(bins)>=1 && all(>(0),diff(bins))
    @assert !final_only || (!control && bins==[1])
    @assert replay===nothing || (!control && !final_only)
    pin=joinpath(root,"pin","prefix.sha256")
    verify_cloud_inputs(root,pin,start,stop)
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    tables=replay_tables(lit,cfg)
    initial=archived_cloud_state(root,cfg,start)
    L=Experiment.check_layout(initial,cfg)
    @assert initial.r[1]==0 && 1<=n<initial.nz && cfg.mesh.mode===:eulerian
    mkdir(out)
    for count in bins
        dir=joinpath(out,"bins-$count")
        mkdir(dir)
        st,stage=copy(initial),copy(initial)
        nk=NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines=H2Coupling(tables,st.nz)
        check_h2_mode(st,cfg,lines)
        record_surface(dir,st,cfg,bc,L,n)
        for ref in (final_only ? stop : start+1):stop
            expected=if replay===nothing
                archived_cloud_state(root,cfg,ref)
            else
                # Only use the recorded time and duration as subdivision targets.
                target,model=Titan.load_checkpoint(joinpath(replay,"bins-1","step-$ref.h5"))
                @assert model==cfg && target.step==ref && target.r==st.r
                target
            end
            origin=_clock(st)
            @assert final_only || Titan.State.clock_after(origin...,expected.dt)==_clock(expected)
            for bin in 1:count
                goal=final_only ? _clock(expected) : Titan.State.clock_after(origin...,expected.dt*(bin/count))
                @assert _clock(st)<goal
                while _clock(st)<goal
                    before=copy(st)
                    gm,transfers=nk.gmres_total,lines.transfers
                    cap=count==1 && control ? Inf : refinement_cap(_clock(st),goal,st.dt_next,cfg.solver.dt_min,true;balanced=!final_only)
                    timing=@timed advance_step!(st,nk,cfg,bc,L;lines,dt_cap=cap,st_g_out=stage)
                    res=timing.value
                    @assert res.ok && res.mode===:trbdf2 && _clock(before)<_clock(st)<=goal
                    @assert st.r==initial.r && st.step==before.step+1
                    if count==1 && control
                        isequal(st,expected) || error("Native replay differs from reference at $ref")
                    end
                    energy=refinement_energy(before,stage,st,cfg,bc,res)
                    step=st.step
                    save_checkpoint(joinpath(dir,"step-$step.h5"),st,cfg)
                    radiation_budget && record_stage_powers(dir,st,L,lines,res)
                    if observe_step !== nothing
                        observe_step(dir,before,stage,st,cfg,L,lines,res)
                    end
                    Experiment.append_row(joinpath(dir,"steps.csv"),
                        (;step,ref,bin,time_s=st.time,time_lo_s=st.time_lo,dt_s=res.dt_used,
                          cap,proposal=before.dt_next,newton=res.niters,gmres=nk.gmres_total-gm,
                          transfers=lines.transfers-transfers,error_estimate=res.err_est,
                          retries=st.ctrl.n_reject_newton-before.ctrl.n_reject_newton+
                                  st.ctrl.n_reject_err-before.ctrl.n_reject_err,
                          wall_s=timing.time,allocated=timing.bytes,peak_rss=Sys.maxrss()))
                    Experiment.append_row(joinpath(dir,"conservation.csv"),
                        (;step,energy.dE_tot,energy.flux_work,energy.src_net,energy.imbalance,
                          h2_held_erg=res.h2.held_erg,h2_escaped_erg=res.h2.escaped_erg))
                    for (label,b) in ((:midpoint,res.h2.midpoint),(:endpoint,res.h2.endpoint))
                        Experiment.append_row(joinpath(dir,"lines.csv"),
                            (;step,stage=label,b.solves,held_erg_s=b.held,escaped_erg_s=b.escaped,
                              b.relative,b.thermal))
                    end
                    record_surface(dir,st,cfg,bc,L,n)
                    println("bins=$count ref=$ref bin=$bin step=$step dt=$(res.dt_used) T=$(st.T[1])")
                    flush(stdout)
                end
            end
            @assert _clock(st)==_clock(expected)
        end
        verify_cloud_inputs(root,pin,start,stop)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=7 || error("Expected TABLES SLICE NEW_OUTPUT START STOP FACES BINS...")
    refine_window(ARGS[1:3]...,parse.(Int,ARGS[4:6])...,parse.(Int,ARGS[7:end]))
end
