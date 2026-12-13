# Read-only replay in a fresh process. Observe the original stage calls
# in a separate, in-memory copy of the identified timestep driver.
using Titan, TOML
using Titan.Trbdf2: H2Coupling, check_h2_mode
using Titan.NewtonKrylov: NKWorkspace
include(joinpath(dirname(Base.active_project()),"scripts","experiment.jl"))
include("replay_tables.jl")
include("verified_cloud.jl")

# The exception has no group index. Read the workspace before another
# residual can reuse it. Require an unambiguous, bitwise match to the
# rejected zone and denominator, including its sign.
function trace_gain(path,e,w)
    k = only(findall(i -> w.dθ[i]==e.ρ && w.Tθ[i]==e.T,eachindex(w.dθ)))
    den = w.kap_P[:,k] .+ w.sig_s_m[:,k]
    g = only(findall(==(e.rnorm),den))
    den[g]<=0 && all(isfinite,den) || error("Expected a rejected VEF source")
    trip = w.cr_trips[k]
    for i in eachindex(den)
        h,he1,he2 = (a.α_bf_net_g[i]/e.ρ for a in (trip.H,trip.He1,trip.He2))
        row = (;zone=k,group=i,rejected=Int(i==g),rho=e.ρ,T=e.T,
               kP=w.kap_P[i,k],kE=w.kap_E[i,k],scatter=w.sig_s_m[i,k],
               denominator=den[i],ross=w.chi_m[i,k],h,he1,he2,other=w.kap_P[i,k]-(h+he1+he2))
        all(isfinite,values(row)) || error("Nonfinite opacity in rejected zone")
        Experiment.append_row(path,row)
    end
end

function record_stage(path,step,proposal,lines,st,old,nk,cfg,bc,L,dt,theta;kwargs...)
    start = lines.transfers
    result = try
        Titan.Trbdf2._solve_stage!(lines,st,old,nk,cfg,bc,L,dt,theta;kwargs...)
    catch e
        println(stderr,"Step $step, proposal $proposal, stage $dt, theta $theta: ",sprint(showerror,e))
        if e isa Titan.FreeEnergyEOS.EOSConvergenceError && e.site=="vef_source: kappa_P + sigma_S <= 0"
            w = Titan.Residuals._resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
            trace_gain(joinpath(dirname(path),"opacity.csv"),e,w)
        end
        rethrow()
    end
    row = (;step,proposal,stage_s=dt,theta,converged=Int(result.converged),
           iterations=result.niters,transfers=lines.transfers-start,
           T1_K=st.T[1],T2_K=st.T[2],T3_K=st.T[3])
    Experiment.append_row(path,row)
    result
end

function observe_driver()
    file = joinpath(pkgdir(Titan),"src/solver/Trbdf2.jl")
    Experiment.digest(file)=="836190cdec89de1769f6ce2c5b70de4cb7ac4b2c6d8c66d61d9c5dbbf7b6ad0b" ||
        error("This replay requires the archived Run 46 driver")
    src = read(file,String)
    body = src[first(findfirst("function advance_step!",src)):prevind(src,first(findfirst("export GAMMA",src)))]
    count("_solve_stage!(",body)==5 || error("Unexpected stage layout")
    body = replace(body,"function advance_step!("=>"function observe_failed_step!(path,",
                   "_solve_stage!("=>"Main.record_stage(path,st_n.step+1,dt,")
    Base.include_string(Titan.Trbdf2,body,file)
end

function failed_retry(tables,root,manifest,out)
    expected,cfg,bc = Experiment.restore(root;exact_runtime=true)
    status = TOML.parsefile(joinpath(root,"status.toml"))
    status["state"]=="failed" && status["failure_mode"]=="failed" &&
        status["step"]==expected.step && status["attempt_dt_s"]<cfg.solver.dt_min ||
        error("Expected a failed retry below the minimum")
    verify_cloud_inputs(root,manifest,expected.step-1,expected.step)
    st,saved = load_checkpoint(joinpath(root,"ck","ck_"*lpad(expected.step-1,9,'0')*".h5"))
    saved==cfg && st.step+1==expected.step || error("Different previous checkpoint")
    L = Experiment.check_layout(st,cfg)
    nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(replay_tables(tables,root),st.nz)
    check_h2_mode(st,cfg,lines)
    path = joinpath(mkdir(out),"stages.csv")
    advance() = Titan.Trbdf2.observe_failed_step!(path,st,nk,cfg,bc,L;lines)
    result = advance()
    result.ok && isequal(st,expected) || error("Last accepted step did not reproduce")
    fail = advance()
    !fail.ok && fail.mode===:failed && fail.dt_used==status["attempt_dt_s"] ||
        error("Retry failure changed")
    for name in fieldnames(typeof(st))
        name===:ctrl && continue
        isequal(getfield(st,name),getfield(expected,name)) || error("Rollback changed $name")
    end
    verify_cloud_inputs(root,manifest,expected.step-1,expected.step)
    println("Reproduced accepted step ",expected.step," and rolled back failed retry ",fail.dt_used)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==4 || error("Expected TABLES RUN MANIFEST NEW_OUT")
    observe_driver()
    Base.invokelatest(failed_retry,ARGS...)
end
