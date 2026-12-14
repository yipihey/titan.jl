# Controlled offline experiments on Run 60. Never resume the live run
# from a trial. --window changes only the rescue direction. --gas-window
# also checks the held gas residual before accepting a converged field.
# --decrease-window adds a second search for excessive radiation
# decreases only after the ordinary projection has failed.
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh Julia process")
include("cloud_krylov_projection.jl")
include("cloud_refinement.jl")
include("cloud_window_steps.jl")
include("cloud_gas_rows.jl")
using Titan.EnergyLedger: check_trbdf2_energy

const try_project = Ref(false)
const check_decreases = length(ARGS)==7 && ARGS[5]=="--decrease-window"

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

function projected_window(lit,root,pin,out,start,stop)
    0 < start < stop || error("Expected an anchor and later endpoint")
    verify_cloud_inputs(root,pin,start-1,stop)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    latest.step>=stop || error("Endpoint not published")
    s = archived_cloud_state(root,cfg,start-1)
    goals = [_clock(archived_cloud_state(root,cfg,k)) for k in (start,stop)]
    mkdir(out)
    tracefile[] = joinpath(out,"search.csv")
    solve_number[] = 0
    function begin_interval(i)
        # Warm the workspace without altering the reference step.
        try_project[] = i>1
        return i==1
    end
    advance_window(lit,root,out,s,cfg,bc,goals,begin_interval;allow_be=true)
    verify_cloud_inputs(root,pin,start-1,stop)
end

function check_material(st,sink,L,cfg,dt,theta,iteration,balance)
    gas = stage_gas(st,sink,L,cfg,dt)
    isfinite(gas.ratio) || error("Invalid material defect")
    limit = cfg.solver.h2_coupling_tol
    # Keep the control identical. Reuse the existing outer iteration
    # and budget when the transfer closed but the gas equation did not.
    repeat_solve = try_project[] && gas.ratio>limit
    Experiment.append_row(joinpath(dirname(tracefile[]),"material.csv"),
        (;step=st.step+1,solve=solve_number[],dt,theta,iteration,balance.relative,
          balance.thermal,gas...,limit,repeat_solve))
    !repeat_solve
end

function install_material_check(root)
    file,body = stage_source(root)
    test = "if max(balance.relative,balance.thermal) <= cfg.solver.h2_coupling_tol"
    count(test,body)==1 || error("Unexpected stage acceptance")
    check = " && Main.check_material(st,sink,L,cfg,dt,θ,iteration,balance)"
    Base.include_string(Titan.Trbdf2,replace(body,test=>test*check),file)
end

window_trial = length(ARGS)==7 && ARGS[5] in ("--window","--gas-window","--decrease-window")
length(ARGS)==5 || window_trial || error("Expected TABLES RUN PIN OUTPUT TARGET_S or [--window|--gas-window|--decrease-window] START STOP")
BLAS.get_num_threads()==1 && Threads.nthreads()==1 || error("Use one thread")
install_probe(ARGS[2];rescue)
if window_trial
    ARGS[5]!="--window" && install_material_check(ARGS[2])
    Base.invokelatest(projected_window,ARGS[1:4]...,parse.(Int,ARGS[6:7])...)
else
    Base.invokelatest(experiment,ARGS[1:4]...,parse(Float64,ARGS[5]))
end
