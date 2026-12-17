# Reproduce selected complete steps and evaluate the unmapped central
# radiation energy equations before any Newton row weighting or masking.
using Titan
using Titan.MeshMotion: face_area
using Titan.NewtonKrylov: NKWorkspace
using Titan.Residuals: build_old_stage, compute_scales, idx_E, residual!, _resid_ws
using Titan.Trbdf2: B_BDF, H2Coupling, advance_step!, check_h2_mode, combine_bdf2_old, GAMMA, C2
using Printf: @sprintf
include(joinpath(dirname(Base.active_project()),"scripts","experiment.jl"))
include("replay_tables.jl")
include("verified_cloud.jl")

function radiation_rows(st,old,cfg,bc,L,dt,θ;boundary=nothing)
    δ = zeros((st.nz+1)*L.neqn)
    R = similar(δ)
    # The held spectral H₂ loss enters the gas equation only. This pass
    # keeps the continuum terms and suppresses the analytic H₂ substitute.
    residual!(R,δ,st,old,compute_scales(st,cfg;dt),cfg,bc,L,dt,θ;
              diag_out=Dict{Symbol,Any}(),prepare_h2=true)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    if boundary !== nothing
        # Same outer area, velocity and radiation field as the stage's
        # divergence. Compare with the diagnostic isotropic pressure work.
        # There is no inner boundary work at r=0.
        for g in 1:L.ng
            E = w.Eθ[g,end]
            f = w.f_edd[g,end]
            Au = w.Aθ[end]*w.uθ[end]
            boundary[g] = (;E,f,Au,iso_erg_s=Au*(E/3),stage_erg_s=Au*(f*E),
                            delta_erg_s=Au*((f*E)-(E/3)))
        end
    end
    A,V = face_area(st.r[2],true),w.dVn[1]
    map(1:L.ng) do g
        E = st.E[g,1]
        old_erg = old.E_vol[g,1]
        change = if hasproperty(st,:E_lo) && g <= size(st.E_lo,1)
            Titan.Residuals._ir_storage(E,st.E_lo[g,1],V,old,1,g)
        elseif g == 1 && hasproperty(st,:ir_lo) && !isempty(st.ir_lo)
            Titan.Residuals._ir_storage(E,st.ir_lo[1],V,old,1)
        else
            E*V-old_erg
        end
        storage = change/dt/A
        residual = R[idx_E(L,g)]/A
        row = (;group=g,stage_s=dt,area_cm2=A,volume_cm3=V,old_erg,E,storage,
               loss=residual-storage,residual)
        if hasproperty(st,:E_lo) && !isempty(st.E_lo)
            row = (;row...,energy_tail=g <= size(st.E_lo,1) ? st.E_lo[g,1] : 0.0)
        elseif hasproperty(st,:ir_lo) && !isempty(st.ir_lo)
            row = (;row...,energy_tail=g==1 ? st.ir_lo[1] : 0.0)
        end
        all(isfinite,values(row)) || error("Nonfinite radiation row")
        row
    end
end

function replay_radiation(tables,root,manifest,out,steps;trial=false,target=Inf)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    cfg.mesh.mode == :eulerian && cfg.mesh.geometry == :spherical &&
        cfg.mesh.regular_centre && latest.r[1] == 0 && cfg.radiation.enabled &&
        cfg.microphysics.include_h2_ali && latest.nh2lev > 0 || error("Expected a fixed spectral cloud")
    1 <= first(steps) <= last(steps) <= latest.step && all(>(0),diff(steps)) ||
        error("Specify increasing published step numbers")
    L = Experiment.check_layout(latest,cfg)
    function read_state(i)
        st,c = load_checkpoint(joinpath(root,"ck",@sprintf("ck_%09d.h5",i)))
        c == cfg && st.step == i && st.r == latest.r || error("Inconsistent checkpoint")
        st
    end
    mkdir(out)
    for k in steps
        verify_cloud_inputs(root,manifest,k-1,k)
        before,expected = read_state(k-1),read_state(k)
        st,stage = copy(before),copy(before)
        nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines = H2Coupling(tables,st.nz)
        check_h2_mode(st,cfg,lines)
        # Experimental endpoints are independent advances. Use the actual
        # accepted duration, which can be smaller than one clock spacing.
        cap = trial ? expected.dt : Inf
        res = advance_step!(st,nk,cfg,bc,L;lines,dt_cap=cap,target,st_g_out=stage)
        res.ok && res.mode == :trbdf2 && res.dt_used == st.dt == expected.dt &&
            st.step == k && st.time == expected.time && st.r == before.r ||
            error("Unmatched step $k at duration $(res.dt_used), mode $(res.mode)")
        if trial
            save_checkpoint(joinpath(out,@sprintf("trial_%09d.h5",k)),st,cfg)
        else
            isequal(st,expected) || error("Step $k did not reproduce exactly")
        end
        old_n = build_old_stage(before,cfg)
        old_s = combine_bdf2_old(before,stage,cfg;bc,old_n)
        isnothing(old_s) && error("Missing BDF history at step $k")
        mid,finish = (Vector{NamedTuple}(undef,L.ng) for _ in 1:2)
        tr = radiation_rows(stage,old_n,cfg,bc,L,GAMMA*st.dt,0.5;boundary=mid)
        en = radiation_rows(st,old_s,cfg,bc,L,C2*st.dt,1.0;boundary=finish)
        verify_cloud_inputs(root,manifest,k-1,k)
        if !trial && hasproperty(res.h2.endpoint,:rad_pressure_erg_s)
            # The regular centre contributes zero. Rebuild the work from
            # individual group pressures and compare with the scalar carried
            # by the accepted solve, preserving the group summation order.
            for (records,balance) in ((mid,res.h2.midpoint),(finish,res.h2.endpoint))
                foldl(+, (r.stage_erg_s for r in records);init=0.0)==balance.rad_pressure_erg_s ||
                    error("Accepted pressure power differs from projected stage at step $k")
            end
            ledger = Titan.EnergyLedger.check_trbdf2_energy(before,stage,st,cfg,bc,st.dt;h2=res.h2)
            row = (;step=k,ledger.dE_tot,ledger.flux_work,ledger.src_net,ledger.imbalance,
                   ledger.rel_imbalance,h2_escaped_erg=res.h2.escaped_erg,h2_held_erg=res.h2.held_erg)
            Experiment.append_row(joinpath(out,"conservation.csv"),row)
        end
        for (point,records,weight) in ((:midpoint,mid,(1+B_BDF)*GAMMA),(:endpoint,finish,C2))
            for (group,record) in enumerate(records)
                all(isfinite,values(record)) || error("Nonfinite outer work")
                Experiment.append_row(joinpath(out,trial ? "trial_work.csv" : "work.csv"),
                    (;step=k,time_s=st.time,time_lo_s=st.time_lo,dt_s=st.dt,point,group,weight,
                      record...,delta_erg=weight*st.dt*record.delta_erg_s))
            end
        end
        for (point,rows) in ((:midpoint,tr),(:endpoint,en)), row in rows
            # A workspace snapshot at return does not describe earlier iterations.
            last_mask = nk.floor_mask[idx_E(L,row.group)]
            info = (;step=k,time_s=st.time,dt_s=st.dt,point,initial_E=before.E[row.group,1],
                    last_mask,res.err_est,row...)
            if trial
                Experiment.append_row(joinpath(out,"trial.csv"),(;independent_trial=true,info...))
            else
                Experiment.append_row(joinpath(out,"radiation.csv"),info)
            end
        end
        println((;step=k,midpoint=tr[1].residual,endpoint=en[1].residual))
        flush(stdout)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    trial = !isempty(ARGS) && first(ARGS) == "--trial"
    trial && popfirst!(ARGS)
    target = Inf
    if !isempty(ARGS) && first(ARGS)=="--until"
        trial && error("A trial already uses the accepted step cap")
        popfirst!(ARGS)
        target = parse(Float64,popfirst!(ARGS))
        0<target<Inf || error("Invalid target")
    end
    length(ARGS)>=5 || error("Expected [--trial | --until SECONDS] TABLES RUN PREFIX NEW_DIR STEP [...]")
    replay_radiation(replay_tables(ARGS[1],ARGS[2]),ARGS[2:4]...,parse.(Int,ARGS[5:end]);trial,target)
end
