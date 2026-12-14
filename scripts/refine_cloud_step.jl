# Julia project must point to the solver that made the managed run.
# Run a single coupled step from disk, then subdivide its physical interval.
# For a free step with a two-part clock use the actual accepted duration.
# Require equality of both clock components even for the refined endpoints.
# --allow-be includes the controller's backward Euler steps. Only compare
# endpoints and integrated budgets then. No TR stage exists for a BE step.
# --radiation records the managed run's unscaled radiation energy
# residuals on each accepted substep, using the actual solver rows.
# --convection also reconstructs heat and H₂ transport at both TR-BDF2 quadrature
# points and, for dynamic runs, momentum at the chosen face (default 1).
# Use --target-step only when the archived step landed on a requested
# output time. Its original proposal can exceed the remaining interval.
# --window-s=SECONDS first reproduces the whole archived step in reference/,
# then compares refinements over just its leading SECONDS in the main output.
# Add --exact-window to preserve the two-part clock when adding SECONDS.
# --trial-reference=PATH uses a separate trial endpoint when testing a
# solver change. The run still supplies the initial state. Reproducing the
# trial exactly is required before interpreting any refined steps.
# The diagnostic calls
# are outside the timed solve. --shells includes --convection and records
# each shell's convective heat from flux differences at the same stages.
include("experiment.jl")
include("replay_tables.jl")
using Titan
using Titan.EnergyLedger: check_trbdf2_energy
using Titan.Trbdf2: H2Coupling, advance_step!, check_h2_mode, _line_snapshot,
                    combine_bdf2_old, GAMMA, B_BDF, C2
using Titan.Residuals: build_old_stage, _resid_ws
using Titan.MeshMotion: face_area, vanleer_face
using Titan.NewtonKrylov: NKWorkspace
using Titan.PrimordialNet: I_H2
using Printf: @sprintf

# The heat flux, tracer and momentum blocks use the stage gas and radiation
# state. None needs the line source in the energy row. Reuse the
# solver's pre-transfer diagnostic pass without refreshing the line cache.
function convection_stage(st,old,cfg,bc,L,dt,θ;shells=false,momentum_face=1)
    sink = _line_snapshot(st,old,cfg,bc,L,dt,θ,nothing)
    j = 2  # first interior face, with zero flux at the regular centre
    w = θ*st.w[j] + (1-θ)*old.w[j]
    r = θ*st.r[j] + (1-θ)*old.r[j]
    flux = sink[:F_conv][j]
    loss = sink[:a_if][j] == 0 ? missing : 2*sink[:U_if][j]*w/sink[:a_if][j]

    # Sample the workspace before the next residual call overwrites it.
    # All three tracer contributions below are positive into shell 1.
    # They advance m*xH2, so advective dilution belongs in the analysis
    # of the fraction, not in the conservative row.
    ws = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    ws.dmθ == sink[:dm] && ws.D_if == sink[:D_if] && ws.xθ == sink[:h2_x] ||
        error("Residual workspace does not match the accepted stage")
    x = view(ws.xθ,I_H2,:)
    face_x = vanleer_face(x,ws.rθ,ws.rcθ,ws.ur[j],j,st.nz)
    mass_in = -ws.dmdt[j]
    mix = ws.C_mix[j]*(x[j]-x[j-1])
    chem = ws.dmθ[1]*sink[:dxH2_dt][1]
    all(isfinite,(face_x,mass_in,mix,chem)) || error("Nonfinite central H₂ budget")
    # At a stage the stored net includes the negative time derivative.
    # Keep it separate from the instantaneous sum of the accelerations.
    momentum = if !cfg.hydro.hydrostatic
        a = sink[:momentum]
        k = momentum_face
        dual(dm) = (dm[k]+dm[k+1])/2
        row = (;old_g=dual(old.dm),old_u=old.u[k+1],new_g=dual(ws.dmn),new_u=st.u[k+1],
               eval_g=dual(ws.dmθ),gravity=a.gravity[k],pressure=a.pressure[k],
               radiation=a.radiation[k],viscosity=a.viscosity[k],advection=a.advection[k],
               excess_accel=a.net[k])
        all(isfinite,values(row)) || error("Nonfinite momentum at face $k")
        row
    end
    # Copy the powers now. The next residual overwrites the workspace.
    power = shells ? [face_area(ws.rθ[i],true)*sink[:F_conv][i] for i in 1:st.nz+1] : nothing
    (;momentum,power,sup=sink[:sup_if][j],loss,w,flux,heating=-face_area(r,true)*flux,
      mass_in,face_x,mix,chem,mass=ws.dmn[1])
end

function convection_budget(before,stage,after,cfg,bc,L,dt;shells=false,momentum_face=1)
    old_n = build_old_stage(before,cfg)
    old_s = combine_bdf2_old(before,stage,cfg;bc,old_n)
    old_s === nothing && error("Cannot reconstruct an accepted BDF2 stage")
    tr = convection_stage(stage,old_n,cfg,bc,L,GAMMA*dt,0.5;shells,momentum_face)
    endpt = convection_stage(after,old_s,cfg,bc,L,C2*dt,1.0;shells,momentum_face)
    # BDF2 extrapolates the first stage increment by (1+B_BDF).
    integrate(a,b) = dt*(GAMMA*(1+B_BDF)*a + C2*b)
    heat = integrate(tr.heating,endpt.heating)
    profiles = if shells
        map(1:after.nz) do k
            a,b = tr.power[k],tr.power[k+1]
            c,d = endpt.power[k],endpt.power[k+1]
            net = integrate(a-b,c-d)
            all(isfinite,(a,b,c,d,net)) || error("Invalid shell power")
            k==1 && net!=heat && error("Central heat disagrees with shell profile")
            (;shell=k,outer_cm=after.r[k+1],tr_inner_erg_s=a,tr_outer_erg_s=b,
              end_inner_erg_s=c,end_outer_erg_s=d,heat_erg=net,
              initial_rho=before.rho[k],final_rho=after.rho[k],
              initial_T=before.T[k],final_T=after.T[k])
        end
    end
    isfinite(heat) || error("Nonfinite convective heat")
    transport = (;tr_sup=tr.sup,tr_loss=tr.loss,tr_w=tr.w,tr_flux=tr.flux,tr_power=tr.heating,
      end_sup=endpt.sup,end_loss=endpt.loss,end_w=endpt.w,end_flux=endpt.flux,
      end_power=endpt.heating,convective_heat_erg=heat,
      initial_g=old_n.dm[1],final_g=endpt.mass,
      initial_x=before.x_chem[I_H2,1],stage_x=stage.x_chem[I_H2,1],final_x=after.x_chem[I_H2,1],
      initial_T=before.T[1],stage_T=stage.T[1],final_T=after.T[1],
      initial_rho=before.rho[1],stage_rho=stage.rho[1],final_rho=after.rho[1],
      tr_in_g_s=tr.mass_in,tr_face_x=tr.face_x,tr_mix_g_s=tr.mix,tr_chem_g_s=tr.chem,
      end_in_g_s=endpt.mass_in,end_face_x=endpt.face_x,end_mix_g_s=endpt.mix,end_chem_g_s=endpt.chem)
    (;transport,profiles,tr=tr.momentum,endpt=endpt.momentum)
end

_clock(s) = (s.time,hasproperty(s,:time_lo) ? s.time_lo : 0.)

# A difference of two two-part clocks need not be one representable
# duration. Halve an inexact final cap instead of crossing the target or
# asking the solver to take a rounding-sized step. Recompute after each
# acceptance, including any controller retry. Never alter an accepted clock.
function refinement_cap(start,goal,proposal,dt_min,free)
    d,e = Titan.State.time_sum(goal[1],-start[1])
    left = d + (e + (goal[2]-start[2]))
    if free
        # A controller proposal just short of a representable cap can
        # also leave a final interval below dt_min. Test the actual clocks.
        stop = Titan.State.clock_after(start...,min(proposal,left))
        if stop != goal && (proposal >= left || Titan.State.clock_after(stop...,dt_min) > goal)
            dt_min <= left/2 <= proposal || error("Two-part target cannot be split above dt_min")
            return left/2
        end
    end
    left
end

function refinement_energy(before,stage,st,cfg,bc,res)
    if res.mode == :trbdf2
        return check_trbdf2_energy(before,stage,st,cfg,bc,res.dt_used;h2=res.h2)
    end
    res.mode in (:be,:be_fallback) || error("Unknown integration mode")
    isnothing(res.h2.midpoint) || error("Unexpected midpoint for backward Euler")
    θ = cfg.solver.integrator == :be ? cfg.solver.theta_be : 1.0
    Titan.EnergyLedger.check_step_energy(before,st,cfg,bc,res.dt_used,θ;h2=res.h2)
end

function refine_cloud_step(tables,dir,out,step,bins;convection=false,shells=false,
                           momentum_face=1,target_step=false,window_s=nothing,trial_reference=nothing,
                           sensitivity_limit=nothing,save_stage=false,observe=nothing,exact_window=false,
                           save_substeps=false,allow_be=false,radiation=false)
    exact_window && (isnothing(window_s) || target_step) &&
        error("An exact window needs a duration and a free reference step")
    if save_stage
        bins == [1] && isnothing(window_s) && isnothing(trial_reference) ||
            error("Only save stages for a single reference interval")
    end
    sensitivity = sensitivity_limit !== nothing
    if sensitivity
        bins == [1] && !target_step && isnothing(window_s) && isnothing(trial_reference) &&
            sensitivity_limit > 0 || error("Sensitivity runs require one free reference interval")
    end
    convection = convection || shells || momentum_face != 1
    if allow_be && (convection || save_stage || save_substeps || observe !== nothing)
        error("TR stage diagnostics require exclusively TR-BDF2 intervals")
    end
    first(bins)==1 && all(>(0),diff(bins)) || error("Start with one interval, then increase")
    latest,cfg,bc = Experiment.restore(dir;exact_runtime=true)
    0 < step <= latest.step || error("Step not published")
    1 <= momentum_face < latest.nz || error("Expected an interior face")
    paths = [joinpath(dir,"ck",@sprintf("ck_%09d.h5",i)) for i in (step-1,step)]
    if trial_reference !== nothing
        paths[2] = trial_reference
    end
    hashes = Experiment.digest.(paths)
    initial,a = load_checkpoint(paths[1])
    expected,b = load_checkpoint(paths[2])
    a == cfg == b && initial.step == step-1 && expected.step == step &&
        _clock(initial) < _clock(expected) && initial.r == expected.r || error("Invalid reference interval")
    L = Experiment.check_layout(initial,cfg)
    if convection
        cfg.mesh.geometry === :spherical && cfg.mesh.mode === :eulerian &&
            cfg.convection.enabled && L.iw > 0 && initial.nz > 1 && cfg.mesh.regular_centre &&
            initial.r[1] == expected.r[1] == 0 || error("Expected a fixed spherical convective cloud")
    end
    mkdir(out)
    if trial_reference !== nothing
        Experiment.append_row(joinpath(out,"trial.csv"),
            (;step,initial_sha256=hashes[1],trial_sha256=hashes[2]))
    end
    stop = expected.time
    precise = hasproperty(initial,:time_lo)
    exact_window && !precise && error("An exact window needs a two-part clock")
    free = !target_step && (window_s === nothing || exact_window)
    duration = isnothing(window_s) ? expected.dt : window_s
    end_clock = _clock(expected)
    if precise && free
        Titan.State.clock_after(_clock(initial)...,expected.dt)==end_clock ||
            error("Reference is not a free step. Check --target-step")
    end
    if window_s !== nothing
        end_clock = exact_window ? Titan.State.clock_after(_clock(initial)...,window_s) :
                                   (initial.time + window_s,0.)
        stop = first(end_clock)
        _clock(initial) < end_clock < _clock(expected) || error("Window must end strictly inside the step")
        refine_cloud_step(tables,dir,joinpath(out,"reference"),step,[1];
                          convection,shells,momentum_face,target_step,trial_reference,allow_be)
        hashes == Experiment.digest.(paths) || error("Reference files changed")
    end
    previous = nothing
    for n in bins
        st,stage = copy(initial),copy(initial)
        nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines = H2Coupling(tables,st.nz)
        check_h2_mode(st,cfg,lines)
        escape = imbalance = 0.0
        for i in 1:n
            goal = if i == n
                end_clock
            elseif precise && free
                Titan.State.clock_after(_clock(initial)...,duration*(i/n))
            else
                (initial.time + (stop-initial.time)*(i/n),0.)
            end
            target,tail = goal
            _clock(st) < goal || error("Unresolvable output time")
            while _clock(st) < goal
                before,gm = copy(st),nk.gmres_total
                if sensitivity && st.step-initial.step >= sensitivity_limit
                    error("Sensitivity work limit reached before the reference clock")
                end
                cap = if n==1 && free && !sensitivity && window_s === nothing
                    Inf
                elseif precise
                    refinement_cap(_clock(st),goal,st.dt_next,cfg.solver.dt_min,free)
                else
                    Experiment.target_cap(st.time,target,st.dt_next,cfg.solver.dt_min)
                end
                # Only a requested one-part output may use the solver's
                # rounding-to-target rule. Never round a free-step clock.
                landing = precise && !free ? (;target) : (;)
                elapsed = @timed advance_step!(st,nk,cfg,bc,L;lines,dt_cap=cap,st_g_out=stage,landing...)
                res = elapsed.value
                info = (;step,bins=n,bin=i,from_s=before.time,target_s=target,time_s=st.time,
                        res.dt_used,res.mode,res.niters,gmres=nk.gmres_total-gm,
                        wall_s=elapsed.time,allocated_bytes=elapsed.bytes,
                        proposal_s=before.dt_next,cap_s=cap,next_s=st.dt_next,
                        rejected_newton=st.ctrl.n_reject_newton-before.ctrl.n_reject_newton,
                        rejected_error=st.ctrl.n_reject_err-before.ctrl.n_reject_err)
                if precise
                    info = (;info...,from_lo_s=before.time_lo,target_lo_s=tail,time_lo_s=st.time_lo)
                end
                supported = res.mode==:trbdf2 || (allow_be && res.mode in (:be,:be_fallback))
                if !(res.ok && supported && _clock(before) < _clock(st) <= goal)
                    Experiment.append_row(joinpath(out,"incomplete.csv"),info)
                    error("Failed, unsupported or out-of-interval step: $info")
                end
                ledger = refinement_energy(before,stage,st,cfg,bc,res)
                if radiation
                    budget = Experiment.radiation_budget(st,L,lines,res)
                    Experiment.append_row(joinpath(out,"radiation.csv"),
                        (;reference=step,bins=n,bin=i,budget...))
                end
                if save_substeps
                    # A bin can contain several accepted steps. The TR stage is
                    # scratch data with no accepted clock, never a restart.
                    seq = st.step-initial.step
                    stem = joinpath(out,"bins-$n-step-$seq")
                    save_checkpoint(stem*"-tr-only.h5",stage,cfg)
                    save_checkpoint(stem*"-end.h5",st,cfg)
                    # Keep the actual thermal rows with their held line field.
                    # The stage populations cannot be recovered from an endpoint.
                    for k in 1:st.nz
                        j = (k-1)*L.neqn + L.it
                        Experiment.append_row(joinpath(out,"thermal.csv"),
                            (;step,bins=n,seq,k,tr=lines.midpoint_rows[j],bdf=lines.endpoint_rows[j]))
                    end
                    Experiment.append_row(joinpath(out,"stage-energy.csv"),
                        (;step,bins=n,bin=i,seq,res.dt_used,res.h2.held_erg,
                          tr_held_erg_s=res.h2.midpoint.held,bdf_held_erg_s=res.h2.endpoint.held,
                          res.h2.escaped_erg,ledger.imbalance,ledger.flux_work,ledger.src_net,ledger.dE_tot))
                end
                # Optional read-only diagnostic, outside the timed solve. The
                # stage object is reused and must not be retained by the observer.
                if observe !== nothing
                    observe(before,stage,st,cfg,bc,L,info,ledger)
                end
                if convection
                    budget = convection_budget(before,stage,st,cfg,bc,L,res.dt_used;shells,momentum_face)
                    interval = (;step,bins=n,bin=i,from_s=before.time,time_s=st.time,res.dt_used)
                    Experiment.append_row(joinpath(out,"convection.csv"),(;interval...,budget.transport...))
                    if shells
                        for profile in budget.profiles
                            Experiment.append_row(joinpath(out,"shells.csv"),(;interval...,profile...))
                        end
                    end
                    if budget.tr !== nothing
                        for (point,terms) in ((:midpoint,budget.tr),(:endpoint,budget.endpt))
                            # Retain the original first-face file schema for archived replays.
                            row = (;interval...,point,terms...)
                            momentum_face == 1 || (row = (;row...,face=momentum_face))
                            Experiment.append_row(joinpath(out,"momentum.csv"),row)
                        end
                    end
                end
                escape += res.h2.escaped_erg
                imbalance += ledger.imbalance
                Experiment.append_row(joinpath(out,"substeps.csv"),
                    (;info...,res.err_est,T=st.T[1],rho=st.rho[1],escaped_erg=res.h2.escaped_erg,
                      ledger.imbalance,ledger.flux_work,ledger.src_net,ledger.dE_tot))
            end
        end
        hashes == Experiment.digest.(paths) || error("Reference files changed")
        _clock(st) == end_clock && st.r == expected.r || error("Unmatched endpoint")
        if n==1 && !sensitivity
            st.step == step || error("Single interval required multiple accepted steps")
            window_s === nothing && !isequal(st,expected) && error("Original step did not reproduce from disk")
        end
        # Diagnostic only. The intermediate state has no accepted clock
        # and must never be used to continue a calculation.
        if save_stage && st.step==step
            save_checkpoint(joinpath(out,"tr-stage-only.h5"),stage,cfg)
        end
        save_checkpoint(joinpath(out,"bins-$n.h5"),st,cfg)
        base = previous === nothing ? (window_s === nothing ? expected : st) : previous.st
        rel(x,y) = maximum(abs,(x .- y)./y)
        row = (;step,bins=n,accepted=st.step-initial.step,time_s=st.time,
               rho=st.rho[1],T=st.T[1],xH2=st.x_chem[I_H2,1],escaped_erg=escape,
               imbalance_erg=imbalance,delta_rho_max=rel(st.rho,base.rho),
               delta_T_max=rel(st.T,base.T),delta_xH2_max=maximum(abs,st.x_chem[I_H2,:]-base.x_chem[I_H2,:]),
               delta_escape_erg=previous === nothing ? missing : escape-previous.escape)
        if precise
            row = (;row...,time_lo_s=st.time_lo)
        end
        Experiment.append_row(joinpath(out,"resolution.csv"),row)
        println(row)
        flush(stdout)
        previous = (;st,escape)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    shells = "--shells" in ARGS
    allow_be = "--allow-be" in ARGS
    radiation = "--radiation" in ARGS
    target_step = "--target-step" in ARGS
    exact_window = "--exact-window" in ARGS
    windows = filter(arg -> startswith(arg,"--window-s="),ARGS)
    window_s = isempty(windows) ? nothing : parse(Float64,split(only(windows),'=';limit=2)[2])
    faces = filter(arg -> startswith(arg,"--momentum-face="),ARGS)
    momentum_face = isempty(faces) ? 1 : parse(Int,split(only(faces),'=';limit=2)[2])
    convection = "--convection" in ARGS || !isempty(faces)
    trials = filter(arg -> startswith(arg,"--trial-reference="),ARGS)
    trial_reference = isempty(trials) ? nothing : split(only(trials),'=';limit=2)[2]
    args = filter(arg -> !(arg in ("--shells","--convection","--target-step","--allow-be","--radiation","--exact-window") || arg in faces || arg in windows || arg in trials),ARGS)
    length(args)>=5 || error("Expected TABLES RUN NEW_OUT STEP 1 [2 4 ...] [--convection|--shells|--allow-be] [--radiation] [--target-step] [--momentum-face=N] [--window-s=SECONDS [--exact-window]]")
    refine_cloud_step(replay_tables(args[1],args[2]),args[2],args[3],parse(Int,args[4]),
                      parse.(Int,args[5:end]);convection,shells,momentum_face,target_step,window_s,exact_window,trial_reference,allow_be,radiation)
end
