# Offline diagnostic only. The existing Newton observer records every
# linear solve and line search. Join them to the outer material solves
# and transfer refreshes, including the attempts lost to rollback.
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh Julia process")
include("cloud_newton_trace.jl")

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

function observe_material(st,dt,theta,iteration,nk,start,before,result)
    elapsed = (time_ns()-start)*1.e-9
    Experiment.append_row(joinpath(dirname(tracefile[]),"solves.csv"),
        (;step=st.step+1,stage_dt=dt,theta,iteration,solve=solve_number[],result.converged,
          result.niters,result.ncauchy,result.trueres,result.dmax,gmres=nk.gmres_total-before,elapsed))
end

function observe_balance(st,b,cfg)
    Experiment.append_row(joinpath(dirname(tracefile[]),"closure.csv"),
        (;step=st.step+1,solve=solve_number[],b.relative,b.thermal,limit=cfg.solver.h2_coupling_tol))
end

function observe_stages(root)
    path = "src/solver/H2Coupling.jl"
    file = joinpath(pkgdir(Titan),path)
    Experiment.digest(file)==Experiment.digest(joinpath(root,"source",path))==
        "0eb9152229aecf09f533ebd62363d19008ee703e6fc193397be4b54ac3a3640b" ||
        error("Expected Run 60 H₂ stage solver")
    src = read(file,String)
    start = first(findfirst("function _solve_stage!(lines::H2Coupling",src))
    body = src[start:last(findnext("\nend\n",src,start))]
    # The first field supplies the starting guess. Each later one
    # measures the closure of the immediately preceding Newton solve.
    transfer = "_transfer!(lines,sink,cfg,bc)"
    count(transfer,body)==2 || error("Unexpected transfer layout")
    body = replace(body,transfer=>"Main.observe_transfer(lines,sink,cfg,bc,st,dt,θ,0)";count=1)
    balance = "balance = _line_balance(sink,lines.ws,dt,iteration)"
    body = replace(body,
        transfer=>"Main.observe_transfer(lines,sink,cfg,bc,st,dt,θ,iteration)",
        "result = newton_solve!"=>"before = nk.gmres_total\n        start = time_ns()\n        result = newton_solve!",
        "niters += result.niters"=>"Main.observe_material(st,dt,θ,iteration,nk,start,before,result)\n        niters += result.niters",
        balance=>balance*"\n        Main.observe_balance(st,balance,cfg)")
    Base.include_string(Titan.Trbdf2,body,file)
end

length(ARGS)>=6 || error("Expected TABLES RUN PIN OUTPUT TARGET_S ANCHOR...")
let (tables,root,pin,out,target)=ARGS[1:5], anchors=parse.(Int,ARGS[6:end])
    observe_newton(root,false,true;gravity=true)
    observe_stages(root)
    mkdir(out)
    for k in anchors
        solve_number[] = 0
        Base.invokelatest(trace_step,tables,root,pin,joinpath(out,string(k)),k,parse(Float64,target),true)
    end
end
