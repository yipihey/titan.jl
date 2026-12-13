# Offline hypothesis test only. Keep masked corrections fixed but include
# their residuals in the augmented Krylov minimization. No restart output.
include("cloud_newton_trace.jl")
using Titan.EnergyLedger: check_trbdf2_energy

function install_trial(root)
    path = "src/solver/GMRES.jl"
    file = joinpath(pkgdir(Titan),path)
    Experiment.digest(file)==Experiment.digest(joinpath(root,"source",path))==
        "e57bea8c4a64eae64d7d915761609d9ce15819387f89326cc7ffa9d5466de3d2" ||
        error("Expected the archived Run 56 GMRES solver")
    src = read(file,String)
    # Retain the full residual space. The projection on Z (the physical
    # correction) remains in place. No change to tolerances or stopping.
    start = first(findfirst("    if has_fmask",src))
    stop = first(findfirst("    β = sqrt",src))
    body = src[1:start-1]*"    @views V[:,1] .= -nk.R0\n"*src[stop:end]
    body = replace(body,"function gmres_solve!"=>"function gmres_full_rows!")
    Base.include_string(Titan.NewtonKrylov,body,file)
    observe_newton(root,false,true;experiment=true)
end

function compare_step(tables,root,pin,out,anchor,target,last;fixed=false,trial=true)
    last > anchor || error("Need an endpoint after the reproduced step")
    verify_cloud_inputs(root,pin,anchor-1,last)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    st = archived_cloud_state(root,cfg,anchor-1)
    L = Experiment.check_layout(st,cfg)
    nk = Titan.NewtonKrylov.NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(replay_tables(tables,root),st.nz)
    tracefile[] = joinpath(mkdir(out),"iterations.csv")
    for k in anchor:(fixed ? last : anchor+1)
        before,stage = copy(st),copy(st)
        include_masked_rows[] = trial && k > anchor
        ref = archived_cloud_state(root,cfg,fixed || k == anchor ? k : last)
        # Force only the archived time caps in the separate controls.
        # An earlier return is a failed match, never a replacement state.
        cap = fixed && k > anchor ? ref.dt : Inf
        gm,tr = nk.gmres_total,lines.transfers
        res = advance_step!(st,nk,cfg,bc,L;lines,target,dt_cap=cap,st_g_out=stage)
        res.ok && res.mode == :trbdf2 || error("No TR-BDF2 endpoint at $k")
        st !== ref && st.step==k && st.dt==res.dt_used || error("Lost trial endpoint")
        Titan.State.clock_after(before.time,before.time_lo,res.dt_used)==(st.time,st.time_lo) ||
            error("Trial clock does not match duration")
        same = isequal(st,ref)
        k == anchor && !same && error("Preceding step failed exact reproduction")
        budget = check_trbdf2_energy(before,stage,st,cfg,bc,res.dt_used;h2=res.h2)
        matched = st.time == ref.time && st.time_lo == ref.time_lo
        diff(x,y) = matched ? maximum(abs.(x.-y)) : missing
        row = (;step=k,trial=include_masked_rows[],same,matched,dt=res.dt_used,
            time_s=st.time,time_lo_s=st.time_lo,ref_step=ref.step,ref_last_dt=ref.dt,
            gmres=nk.gmres_total-gm,transfers=lines.transfers-tr,
            rejections=st.ctrl.n_reject_newton-before.ctrl.n_reject_newton,
            res.niters,res.err_est,budget.imbalance,h2_escaped_erg=res.h2.escaped_erg,
            centre_K=st.T[1],rho=st.rho[1],max_dT=diff(st.T,ref.T),
            max_drho=diff(st.rho,ref.rho),max_dx=diff(st.x_chem,ref.x_chem),
            max_du=diff(st.u,ref.u),max_pop=diff(st.h2_pops,ref.h2_pops))
        Experiment.append_row(joinpath(out,"comparison.csv"),row)
        println(row)
        flush(stdout)
        fixed && !matched && error("Failed to match the reference clock at $k")
    end
    verify_cloud_inputs(root,pin,anchor-1,last)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    fixed = length(ARGS)==8 && ARGS[8]=="--fixed-pair"
    length(ARGS) in (6,7) || fixed || error("Expected TABLES RUN PIN FRESH_OUTPUT ANCHOR TARGET_S [COMPARE_STEP [--fixed-pair]]")
    install_trial(ARGS[2])
    anchor = parse(Int,ARGS[5])
    last = length(ARGS)>=7 ? parse(Int,ARGS[7]) : anchor+1
    target = parse(Float64,ARGS[6])
    if fixed
        out = mkdir(ARGS[4])
        for trial in (false,true)
            solve_number[] = 0
            dest = joinpath(out,trial ? "trial" : "control")
            Base.invokelatest(compare_step,ARGS[1:3]...,dest,anchor,target,last;fixed,trial)
        end
    else
        Base.invokelatest(compare_step,ARGS[1:4]...,anchor,target,last)
    end
end
