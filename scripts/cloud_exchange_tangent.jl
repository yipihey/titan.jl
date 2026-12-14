# Offline finite differences of the fully coupled one-step map.
# Never save a perturbed state or use one for a managed restart.
include("refine_cloud_step.jl")
include("verified_cloud.jl")

function pair_capacity(initial,cfg,k)
    # Centred derivative of material energy with respect to log temperature
    # at fixed density, composition, radiation and shell volume.
    h = 2.0^-13
    lo,hi = copy(initial),copy(initial)
    pair = k:k+1
    lo.T[pair] .*= exp(-h)
    hi.T[pair] .*= exp(h)
    a,b = build_old_stage(lo,cfg),build_old_stage(hi,cfg)
    a.dm == b.dm || error("Shell mass changed")
    C = a.dm[pair] .* (b.e_int[pair] .- a.e_int[pair]) ./ (2h)
    all(x -> isfinite(x) && x>0,C) || error("Unresolved heat capacity")
    C
end

function exchange_trial(initial,expected,cfg,bc,L,tables,k,C,h,n,out)
    st = copy(initial)
    # Positive h makes the outer shell hotter. Arrange equal and opposite
    # increments of material energy to linear order, and measure both.
    st.T[k] *= exp(-h*C[2]/sum(C))
    st.T[k+1] *= exp(h*C[1]/sum(C))
    a,b = build_old_stage(initial,cfg),build_old_stage(st,cfg)
    a.dm == b.dm || error("Displaced mass")
    energy(i) = a.dm[i]*(b.e_int[i]-a.e_int[i])
    step = expected.step
    label = (;step,k,n,h)
    start = (;Ti0=st.T[k],To0=st.T[k+1],dUi=energy(k),dUo=energy(k+1))
    nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(tables,st.nz)
    check_h2_mode(st,cfg,lines)
    stage = copy(st)
    face = inner = outer = 0.
    for i in 1:n
        before = copy(st)
        goal = i == n ? _clock(expected) : Titan.State.clock_after(_clock(initial)...,expected.dt*(i/n))
        cap = n == 1 ? Inf : refinement_cap(_clock(st),goal,st.dt_next,cfg.solver.dt_min,true)
        trial = @timed advance_step!(st,nk,cfg,bc,L;lines,dt_cap=cap,st_g_out=stage)
        r = trial.value
        dt = r.dt_used
        r.ok && r.mode == :trbdf2 && _clock(st)==goal && dt==expected.dt/n &&
            st.r == initial.r && st.ctrl.n_reject_err==before.ctrl.n_reject_err &&
            st.ctrl.n_reject_newton==before.ctrl.n_reject_newton ||
            error("Changed step or controller retry at $label interval $i")
        if iszero(h) && n==1
            isequal(st,expected) || error("Original state did not reproduce")
        end
        budget = convection_budget(before,stage,st,cfg,bc,L,dt;shells=true,momentum_face=k)
        p,q = budget.profiles[k:k+1]
        p.tr_outer_erg_s==q.tr_inner_erg_s && p.end_outer_erg_s==q.end_inner_erg_s ||
            error("Inconsistent common face")
        face += dt*(GAMMA*(1+B_BDF)*p.tr_outer_erg_s + C2*p.end_outer_erg_s)
        inner += p.heat_erg
        outer += q.heat_erg
        ledger = refinement_energy(before,stage,st,cfg,bc,r)
        Experiment.append_row(joinpath(out,"steps.csv"),
            (;label...,i,dt,r.niters,r.err_est,wall_s=trial.time,allocated_bytes=trial.bytes,
              r.h2.escaped_erg,ledger.imbalance,ledger.flux_work,ledger.src_net,ledger.dE_tot))
    end
    row = (;label...,start...,Ti=st.T[k],To=st.T[k+1],ri=st.rho[k],ro=st.rho[k+1],
           u=st.u[k+1],w=st.w[k+1],xHi=st.x_chem[I_H2,k],xHo=st.x_chem[I_H2,k+1],
           face,inner,outer,time=st.time,time_lo=st.time_lo)
    all(isfinite,values(row)) || error("Nonfinite exchange trial")
    Experiment.append_row(joinpath(out,"trials.csv"),row)
    println(label)
    flush(stdout)
end

function exchange_probe(path,root,pin,out,k,steps)
    selected = sort(unique(vcat(steps,steps .- 1)))
    verify_cloud_inputs(root,pin,selected)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    tables = replay_tables(path,cfg)
    cfg.convection.enabled && cfg.microphysics.include_h2_ali && uses_cia(cfg) &&
        cfg.radiation.transient_ir && bc.ext_halo !== nothing && latest.r[1]==0 &&
        1 < k < latest.nz-1 || error("Expected coupled cloud with a regular centre")
    mkdir(out)
    for step in steps
        initial,expected = [archived_cloud_state(root,cfg,j) for j in step-1:step]
        L = Experiment.check_layout(initial,cfg)
        initial.dt_next==expected.dt || error("Select a free step without retries")
        C = pair_capacity(initial,cfg,k)
        for n in (1,2), h in (0.,-2.0^-12,2.0^-12,-2.0^-13,2.0^-13)
            exchange_trial(initial,expected,cfg,bc,L,tables,k,C,h,n,out)
        end
        verify_cloud_inputs(root,pin,selected)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS)>=6 || error("Expected TABLES RUN PIN NEW_OUT FACE STEP [STEP ...]")
    exchange_probe(ARGS[1:4]...,parse(Int,ARGS[5]),parse.(Int,ARGS[6:end]))
end
