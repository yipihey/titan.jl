# Controlled offline experiments on Runs 60 and 63. Never resume the live run
# from a trial. --window changes only the rescue direction. --gas-window
# also checks the held gas residual before accepting a converged field.
# --decrease-window adds a second search for excessive radiation
# decreases only after the ordinary projection has failed.
# --native-retry keeps the original Newton directions. A failed gas
# check rejects the stage immediately through the existing controller.
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh Julia process")
include("cloud_krylov_projection.jl")
include("cloud_refinement.jl")
include("cloud_window_steps.jl")
include("cloud_gas_rows.jl")
using Titan.EnergyLedger: check_trbdf2_energy

const try_project = Ref(false)
const lw_rows = !isempty(ARGS) && ARGS[1]=="--lw-rows"
if lw_rows
    popfirst!(ARGS)
    include("cloud_lw_rows.jl")
end
const gas_mode = !isempty(ARGS) && ARGS[1] in ("--gas-exit","--gas-merit") ? popfirst!(ARGS) : ""
const gas_after = !isempty(ARGS) && startswith(ARGS[1],"--gas-after=") ?
    parse(Int,split(popfirst!(ARGS),'=';limit=2)[2]) : nothing
const subdivisions = !isempty(ARGS) && startswith(ARGS[1],"--parts=") ?
    (parse(Int,split(popfirst!(ARGS),'=';limit=2)[2]),) : (1,2,4)
const series = length(ARGS)==8 && ARGS[5]=="--decrease-series"
const check_decreases = series || (length(ARGS)==7 && ARGS[5]=="--decrease-window")
const native_retry = length(ARGS)==7 && ARGS[5]=="--native-retry"
isempty(gas_mode) || check_decreases || error("Use gas probes with --decrease-window or --decrease-series")
subdivisions==(1,2,4) || (series && only(subdivisions) in (1,2,4)) || error("Invalid series subdivision")
isnothing(gas_after) || (series && !isempty(gas_mode) && gas_after>parse(Int,ARGS[6])) ||
    error("A delayed switch requires a gas probe after the warmup in a series")

inner_active(st) = try_project[] && (isnothing(gas_after) || st.step>=gas_after)

# Recompute the physical stage rows with the very same held line field.
# This costs an extra residual evaluation, never another line transfer.
function check_held_gas(st,old,cfg,bc,L,dt,theta,grid,it,site)
    inner_active(st) || return true
    old.lines === nothing && error("Missing held field")
    sink=Titan.Trbdf2._line_snapshot(st,old,cfg,bc,L,dt,theta,grid)
    gas=stage_gas(st,sink,L,cfg,dt)
    isfinite(gas.ratio) || error("Nonfinite held gas error")
    limit=cfg.solver.h2_coupling_tol
    pass=gas.ratio<=limit
    Experiment.append_row(joinpath(dirname(tracefile[]),"held.csv"),
        (;step=st.step+1,solve=solve_number[],dt,theta,it,site,gas...,limit,pass))
    pass
end

# Keep the original scale if it is stricter. At a weighted residual
# of newton_tol this scale corresponds to the acoustic energy test.
# Freeze at this iterate for the line search. Combined energy rows
# need the explicit decomposition in check_held_gas instead.
function gas_merit!(scale,st,old,cfg,bc,L,dt,theta,grid,therm)
    inner_active(st) || return
    sink=Titan.Trbdf2._line_snapshot(st,old,cfg,bc,L,dt,theta,grid)
    dm,cs=sink[:dm],sink[:cs]
    ratio=cfg.solver.h2_coupling_tol/cfg.solver.newton_tol
    for k in 1:st.nz
        therm[k] && continue
        j=(k-1)*L.neqn+L.it
        rate=dm[k]*cs[k]^2/dt*ratio
        0<rate<Inf || error("Invalid acoustic power scale")
        scale[j]=min(scale[j]>0 ? scale[j] : 1.,rate)
    end
end

function gas_hooks(body)
    isempty(gas_mode) && return body
    test="if _admissible_convection(st, L, cfg, sc_it, tol)"
    count(test,body)==2 || error("Unexpected Newton exits")
    sites=(:stalled,:correction)
    for (site,r) in reverse(collect(zip(sites,findall(test,body))))
        hook=" && Main.check_held_gas(st,old,cfg,bc,L,dt,θ,u_grid_prescribed,it,:$site)"
        body=body[1:last(r)]*hook*body[nextind(body,last(r)):end]
    end
    if gas_mode=="--gas-merit"
        marker="            trueres = 0.0"
        count(marker,body)==1 || error("Unexpected residual scaling")
        hook="            Main.gas_merit!(row_mer,st,old,cfg,bc,L,dt,θ,u_grid_prescribed,sc_it.rad_therm)\n"
        body=replace(body,marker=>hook*marker)
    end
    body
end

function search_projection(args...)
    result = probe(args...)
    if check_decreases && isnothing(result)
        path = joinpath(dirname(tracefile[]),"decreases.csv")
        return probe(args...;indices=:decreases,logfile=path,inspect=true)
    end
    result
end

# Evaluated inside newton_solve! in this Julia process only. The ordinary
# Newton and active-set searches already failed. Keep did_cauchy=true
# for the rescue convergence test, Jacobian rebuild and step controller.
const rescue = """
if Main.try_project[] && Main.last_column[]>0 && Main.basis_mask[]==nk.floor_mask
    projection = Main.search_projection(st,old,nk,cfg,bc,L,sc_it,dt,θ,it,δ_zero,trace_x_weight,
                            underflow_guard,u_grid_prescribed,tpre_it,row_mer,w_row,merit0)
    if projection !== nothing
        α = projection.alpha
        copyto!(nk.δ,Main.scratch[].δ)
        merit1 = _trial_merit!(st_try,st,nk,δ_zero,sc_it,old,cfg,bc,L,dt,θ,α,
                                underflow_guard,u_grid_prescribed,tpre_it,row_mer,w_row)
        merit1==projection.merit || error("Different projected merit on reevaluation")
        dmax_acc, _ = _measure_step_dmax(st,nk.δ,w_row,L,trace_x_weight,α,sc_it)
        copyto!(st,st_try)
        accepted = true
        α_acc = α
        merit1_acc = merit1
        break
    end
end
"""

function measure(root,pin,folder,target,cfg,bc,tables,mode)
    fixed = mode in (:fixed_control,:fixed_project)
    active = mode in (:free_project,:fixed_project)
    tracefile[] = joinpath(folder,string(mode)*"_search.csv")
    solve_number[] = 0
    st = archived_cloud_state(root,cfg,149)
    stage = copy(st)
    L = Experiment.check_layout(st,cfg)
    nk = NK.NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(tables,st.nz)
    for k in 150:(mode==:free_project ? 151 : 153)
        prev = copy(st)
        ref = archived_cloud_state(root,cfg,mode==:free_project && k==151 ? 153 : k)
        try_project[] = active && k>150
        gm,tr,re = nk.gmres_total,lines.transfers,lines.reuses
        cap = fixed && k>150 ? ref.dt : Inf
        timing = @timed advance_step!(st,nk,cfg,bc,L;lines,target,dt_cap=cap,st_g_out=stage)
        res = timing.value
        res.ok && res.mode==:trbdf2 && st.step==k && st.dt==res.dt_used ||
            error("No TR-BDF2 advance at $k")
        Titan.State.clock_after(prev.time,prev.time_lo,res.dt_used)==(st.time,st.time_lo) ||
            error("Different accumulated time")
        if k==150
            Titan.State.clock_after(st.time,st.time_lo,st.dt_next)==
                _endpoint_clock(archived_cloud_state(root,cfg,153)) || error("Unmatched free proposal")
        end
        matched = _endpoint_clock(st)==_endpoint_clock(ref)
        same = isequal(st,ref)
        (k==150 || mode==:control) && !same && error("Failed exact control at $k")
        b = check_trbdf2_energy(prev,stage,st,cfg,bc,res.dt_used;h2=res.h2)
        diff(x,y) = matched ? maximum(abs.(x.-y)) : missing
        row = (;mode,k,reference=ref.step,matched,same,time_s=st.time,time_lo_s=st.time_lo,
            dt_s=st.dt,gmres=nk.gmres_total-gm,transfers=lines.transfers-tr,reuses=lines.reuses-re,
            rejections=st.ctrl.n_reject_newton-prev.ctrl.n_reject_newton,
            rejected_error=st.ctrl.n_reject_err-prev.ctrl.n_reject_err,
            res.niters,res.err_est,b.imbalance,escaped_erg=res.h2.escaped_erg,
            centre_K=st.T[1],rho=st.rho[1],max_dT=diff(st.T,ref.T),
            max_drho=diff(st.rho,ref.rho),max_dx=diff(st.x_chem,ref.x_chem),
            max_du=diff(st.u,ref.u),max_pop=diff(st.h2_pops,ref.h2_pops),
            wall_s=timing.time,compile_s=timing.compile_time,bytes=timing.bytes)
        Experiment.append_row(joinpath(folder,"steps.csv"),row)
        println(row)
        flush(stdout)
        matched || break
    end
    verify_cloud_inputs(root,pin,149,153)
end

_endpoint_clock(s) = (s.time,s.time_lo)

function experiment(lit,root,pin,folder,target)
    verify_cloud_inputs(root,pin,149,153)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    tables = replay_tables(lit,root)
    mkdir(folder)
    for mode in (:control,:free_project,:fixed_control,:fixed_project)
        measure(root,pin,folder,target,cfg,bc,tables,mode)
    end
end

function projected_window(lit,root,pin,out,start,stop;clock_file=nothing,bins=1)
    0 < start < stop || error("Expected an anchor and later endpoint")
    verify_cloud_inputs(root,pin,start-1,stop)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    latest.step>=stop || error("Endpoint not published")
    s = archived_cloud_state(root,cfg,start-1)
    goals = [_clock(archived_cloud_state(root,cfg,k)) for k in (start,stop)]
    if !isnothing(clock_file)
        goals = accepted_clocks(clock_file,s,goals,2;subdivide=bins)
    end
    mkdir(out)
    tracefile[] = joinpath(out,"search.csv")
    solve_number[] = 0
    function begin_interval(i)
        # Warm the workspace without altering the reference step.
        try_project[] = i>1 && !native_retry
        return i==1
    end
    advance_window(lit,root,out,s,cfg,bc,goals,begin_interval;allow_be=true)
    verify_cloud_inputs(root,pin,start-1,stop)
end

function check_material(st,sink,L,cfg,dt,theta,iteration,balance,active,old)
    lw_rows && record_lw(st,sink,L,cfg,dt,theta,old)
    gas = stage_gas(st,sink,L,cfg,dt)
    isfinite(gas.ratio) || error("Invalid material defect")
    limit = cfg.solver.h2_coupling_tol
    failed = active && gas.ratio>limit
    action = native_retry ? (;reject_stage=failed) : (;repeat_solve=failed)
    filename = native_retry ? "admission.csv" : "material.csv"
    Experiment.append_row(joinpath(dirname(tracefile[]),filename),
        (;step=st.step+1,solve=solve_number[],dt,theta,iteration,balance.relative,
          balance.thermal,gas...,limit,action...))
    !failed
end

function install_material_check(root,start)
    file,body = stage_source(root)
    # A rejected gas check must refresh from a transferred field. The
    # secant branch predicts only for !small, so the repeat stays unmixed.
    test = occursin("balance, defect =",body) ? "if small && !predicted" :
        "if max(balance.relative,balance.thermal) <= cfg.solver.h2_coupling_tol"
    count(test,body)==1 || error("Unexpected stage acceptance")
    call = "Main.check_material(st,sink,L,cfg,dt,θ,iteration,balance,st.step >= $start,coupled)"
    if native_retry
        # Count stage solves without replacing Newton or instrumenting GMRES.
        entry = "result = newton_solve!"
        count(entry,body)==1 || error("Unexpected stage solve")
        body = replace(body,entry=>"Main.solve_number[] += 1\n        "*entry)
        check = "\n            $call || return (;converged=false,niters,dmax=Inf,trueres=Inf,ncauchy)"
    else
        check = " && "*call
    end
    Base.include_string(Titan.Trbdf2,replace(body,test=>test*check),file)
end

windows = ("--window","--gas-window","--decrease-window","--native-retry")
window_trial = length(ARGS)==7 && ARGS[5] in windows
length(ARGS)==5 || window_trial || series ||
    error("Expected TABLES RUN PIN OUTPUT TARGET_S or $(join(windows,'|')) START STOP or --decrease-series START STOP SEQUENCE")
BLAS.get_num_threads()==1 && Threads.nthreads()==1 || error("Use one thread")
native_retry || install_probe(ARGS[2];rescue,modify=gas_hooks)
if series
    start,stop = parse.(Int,ARGS[6:7])
    install_material_check(ARGS[2],start)
    mkdir(ARGS[4])
    for bins in subdivisions
        # Only the target times come from the trial. Restart every path
        # at the archived control with fresh state, Newton and H₂ caches.
        folder = joinpath(ARGS[4],"bins-$bins")
        Base.invokelatest(projected_window,ARGS[1:3]...,folder,start,stop;clock_file=ARGS[8],bins)
    end
elseif window_trial
    ARGS[5]!="--window" && install_material_check(ARGS[2],parse(Int,ARGS[6]))
    Base.invokelatest(projected_window,ARGS[1:4]...,parse.(Int,ARGS[6:7])...)
else
    Base.invokelatest(experiment,ARGS[1:4]...,parse(Float64,ARGS[5]))
end
