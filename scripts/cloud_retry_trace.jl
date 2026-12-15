# Offline diagnostic only. The existing Newton observer records every
# linear solve and line search. Join them to the outer material solves
# and transfer refreshes, including the attempts lost to rollback.
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh Julia process")
include("cloud_newton_trace.jl")
include("cloud_gas_rows.jl")

# Observe both successful Newton exits. A stalled line search uses the
# starting rows, while an accepted correction uses the trial rows.
function exit_hooks(body)
    start = "return (converged = true, niters = it, dmax = min"
    trial = "return (converged = true, niters = it, dmax = (qs_conv"
    count(start,body)==count(trial,body)==1 || error("Unexpected Newton exits")
    replace(body,
        start=>"Main.record_exit(st,L,it,dt,θ,nk.R0,row_mer,w_row,trueres,max(0.5*tol,1e-10),:stalled)\n"*start,
        trial=>"Main.record_exit(st,L,it,dt,θ,nk.R_try,row_mer,w_fin,tr_f,tr_cap,step_conv ? :step : qs_conv ? :quasistatic : :rescue)\n"*trial)
end

function record_exit(st,L,it,dt,theta,residual,scale,weight,norm,cap,branch)
    scaled(i) = (scale[i]>0 ? abs(residual[i])/scale[i] : abs(residual[i]))*weight[i]
    peak,i = findmax(scaled,eachindex(residual))
    peak==norm && peak<=cap || error("Wrong accepted residual")
    gas = [(k-1)*L.neqn+L.it for k in 1:st.nz]
    gas_norm,node = findmax(scaled,gas)
    j = gas[node]
    Experiment.append_row(joinpath(dirname(tracefile[]),"exits.csv"),
        (;step=st.step+1,solve=solve_number[],it,dt,theta,branch,cap,norm,
          peak_node=cld(i,L.neqn),peak_row=mod1(i,L.neqn),gas_norm,node,
          gas_scale=scale[j],gas_weight=weight[j],gas_peak_power=residual[j],
          gas_power=sum(residual[k] for k in gas)))
end

function record_gas(st,sink,L,cfg,dt,theta)
    gas = stage_gas(st,sink,L,cfg,dt)
    Experiment.append_row(joinpath(dirname(tracefile[]),"gas.csv"),
        (;step=st.step+1,solve=solve_number[],dt,theta,gas...))
end

function observe_transfer(lines,sink,cfg,bc,st,dt,theta,iteration)
    tr,re = lines.transfers,lines.reuses
    t = time_ns()
    field = Titan.Trbdf2._transfer!(lines,sink,cfg,bc)
    elapsed = (time_ns()-t)*1.e-9
    Experiment.append_row(joinpath(dirname(tracefile[]),"transfer.csv"),
        (;step=st.step+1,stage_dt=dt,theta,iteration,solve=solve_number[]+Int(iteration==0),
          transfers=lines.transfers-tr,reuses=lines.reuses-re,elapsed))
    field
end

function observe_material(st,dt,theta,iteration,nk,start,before,result,predicted)
    elapsed = (time_ns()-start)*1.e-9
    extra = isnothing(predicted) ? (;) : (;predicted)
    Experiment.append_row(joinpath(dirname(tracefile[]),"solves.csv"),
        (;step=st.step+1,stage_dt=dt,theta,iteration,solve=solve_number[],result.converged,
          result.niters,result.ncauchy,result.trueres,result.dmax,gmres=nk.gmres_total-before,elapsed,extra...))
end

function observe_balance(st,b,cfg)
    Experiment.append_row(joinpath(dirname(tracefile[]),"closure.csv"),
        (;step=st.step+1,solve=solve_number[],b.relative,b.thermal,limit=cfg.solver.h2_coupling_tol))
end

function observe_stages(root;exits=false,transform=identity)
    file,body = stage_source(root)
    # The first field supplies the starting guess. Each later one
    # measures the closure of the immediately preceding Newton solve.
    transfer = "_transfer!(lines,sink,cfg,bc)"
    count(transfer,body)==2 || error("Unexpected transfer layout")
    body = replace(body,transfer=>"Main.observe_transfer(lines,sink,cfg,bc,st,dt,θ,0)";count=1)
    secant = occursin("balance, defect =",body)
    prediction = secant ? "predicted" : "nothing"
    balance = secant ?
        "first_thermal = balance.first_thermal" : "balance = _line_balance(sink,lines.ws,dt,iteration)"
    count(balance,body)==1 || error("Unexpected balance layout")
    body = replace(body,
        transfer=>"Main.observe_transfer(lines,sink,cfg,bc,st,dt,θ,iteration)",
        "result = newton_solve!"=>"before = nk.gmres_total\n        start = time_ns()\n        result = newton_solve!",
        "niters += result.niters"=>"Main.observe_material(st,dt,θ,iteration,nk,start,before,result,$prediction)\n        niters += result.niters",
        balance=>balance*"\n        Main.observe_balance(st,balance,cfg)")
    if exits
        body = replace(body,balance=>"Main.record_gas(st,sink,L,cfg,dt,θ)\n        "*balance)
    end
    Base.include_string(Titan.Trbdf2,transform(body),file)
end

const endpoint_trial = !isempty(ARGS) && ARGS[1]=="--endpoint-trial"
const exits = endpoint_trial || (!isempty(ARGS) && ARGS[1]=="--exits")
exits && popfirst!(ARGS)
length(ARGS)>=6 || error("Expected [--exits | --endpoint-trial] TABLES RUN PIN OUTPUT TARGET_S ANCHOR...")
endpoint_trial && include("cloud_endpoint_trial.jl")
let (tables,root,pin,out,target)=ARGS[1:5], anchors=parse.(Int,ARGS[6:end])
    observe_newton(root,false,true;gravity=true,
                   observe_exit=endpoint_trial ? endpoint_newton : exits ? exit_hooks : identity)
    observe_stages(root;exits,transform=endpoint_trial ? endpoint_stage : identity)
    endpoint_trial && install_endpoint_trial(root)
    mkdir(out)
    for k in anchors
        solve_number[] = 0
        Base.invokelatest(trace_step,tables,root,pin,joinpath(out,string(k)),k,parse(Float64,target),true)
    end
end
