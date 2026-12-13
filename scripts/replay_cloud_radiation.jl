# Reproduce selected complete steps and evaluate the unmapped central
# radiation energy equations before any Newton row weighting or masking.
using Titan
using Titan.MeshMotion: face_area
using Titan.NewtonKrylov: NKWorkspace
using Titan.Residuals: build_old_stage, compute_scales, idx_E, residual!, _resid_ws
using Titan.Trbdf2: H2Coupling, advance_step!, check_h2_mode, combine_bdf2_old, GAMMA, C2
using Printf: @sprintf
include(joinpath(dirname(Base.active_project()),"scripts","experiment.jl"))
include("replay_tables.jl")
include("verified_cloud.jl")

function radiation_rows(st,old,cfg,bc,L,dt,θ)
    δ = zeros((st.nz+1)*L.neqn)
    R = similar(δ)
    # The held spectral H₂ loss enters the gas equation only. This pass
    # keeps the continuum terms and suppresses the analytic H₂ substitute.
    residual!(R,δ,st,old,compute_scales(st,cfg;dt),cfg,bc,L,dt,θ;
              diag_out=Dict{Symbol,Any}(),prepare_h2=true)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    A,V = face_area(st.r[2],true),w.dVn[1]
    map(1:L.ng) do g
        E = st.E[g,1]
        old_erg = old.E_vol[g,1]
        storage = (E*V-old_erg)/dt/A
        residual = R[idx_E(L,g)]/A
        row = (;group=g,stage_s=dt,area_cm2=A,volume_cm3=V,old_erg,E,storage,
               loss=residual-storage,residual)
        all(isfinite,values(row)) || error("Nonfinite radiation row")
        row
    end
end

function replay_radiation(tables,root,manifest,out,steps;trial=false)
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
        res = advance_step!(st,nk,cfg,bc,L;lines,dt_cap=cap,st_g_out=stage)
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
        tr = radiation_rows(stage,old_n,cfg,bc,L,GAMMA*st.dt,0.5)
        en = radiation_rows(st,old_s,cfg,bc,L,C2*st.dt,1.0)
        verify_cloud_inputs(root,manifest,k-1,k)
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
    length(ARGS)>=5 || error("Expected [--trial] TABLES RUN PREFIX NEW_DIR STEP [...]")
    replay_radiation(replay_tables(ARGS[1],ARGS[2]),ARGS[2:4]...,parse.(Int,ARGS[5:end]);trial)
end
