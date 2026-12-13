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

function compare_step(tables,root,pin,out,anchor,target)
    verify_cloud_inputs(root,pin,anchor-1,anchor+1)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    function archived(k)
        st,c = load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",k)))
        c==cfg && st.step==k || error("Unexpected archive")
        st
    end
    st = archived(anchor-1)
    L = Experiment.check_layout(st,cfg)
    nk = Titan.NewtonKrylov.NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(replay_tables(tables,root),st.nz)
    tracefile[] = joinpath(mkdir(out),"iterations.csv")
    for k in anchor:anchor+1
        before,stage = copy(st),copy(st)
        include_masked_rows[] = k > anchor
        gm,tr = nk.gmres_total,lines.transfers
        res = advance_step!(st,nk,cfg,bc,L;lines,target,st_g_out=stage)
        res.ok && res.mode == :trbdf2 || error("No TR-BDF2 endpoint at $k")
        ref = archived(k)
        same = isequal(st,ref)
        k == anchor && !same && error("Preceding step failed exact reproduction")
        budget = check_trbdf2_energy(before,stage,st,cfg,bc,res.dt_used;h2=res.h2)
        matched = st.time == ref.time && st.time_lo == ref.time_lo
        diff(x,y) = matched ? maximum(abs.(x.-y)) : missing
        row = (;step=k,trial=include_masked_rows[],same,matched,dt=res.dt_used,
            ref_dt=ref.dt,gmres=nk.gmres_total-gm,transfers=lines.transfers-tr,
            rejections=st.ctrl.n_reject_newton-before.ctrl.n_reject_newton,
            res.niters,res.err_est,budget.imbalance,h2_escaped_erg=res.h2.escaped_erg,
            centre_K=st.T[1],rho=st.rho[1],max_dT=diff(st.T,ref.T),
            max_drho=diff(st.rho,ref.rho),max_dx=diff(st.x_chem,ref.x_chem))
        Experiment.append_row(joinpath(out,"comparison.csv"),row)
        println(row)
        flush(stdout)
    end
    verify_cloud_inputs(root,pin,anchor-1,anchor+1)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==6 || error("Expected TABLES RUN PIN FRESH_OUTPUT ANCHOR TARGET_S")
    install_trial(ARGS[2])
    Base.invokelatest(compare_step,ARGS[1:4]...,parse(Int,ARGS[5]),parse(Float64,ARGS[6]))
end
