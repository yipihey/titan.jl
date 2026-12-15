# Offline comparison. The only intervention is in the choice of field
# for the next solve. Never use trial checkpoints to restart a managed run.
include("cloud_line_window.jl")
include("cloud_gas_rows.jl")
using LinearAlgebra: BLAS

function observe_line(st,sink,L,cfg,dt,theta,x,result,previous,predicted)
    limit = cfg.solver.h2_coupling_tol
    d = max(x.thermal,x.relative)
    small = d <= limit
    eligible = !small && previous !== nothing && x.solves+2 <= cfg.solver.newton_max_iter
    # Model a single geometric contraction. Multiplying by d/d0 avoids
    # squaring a large absolute defect. A forecast can only defer mixing.
    estimate = eligible ? d*(d/previous.norm) : Inf
    defer = accelerate[] && eligible && isfinite(estimate) && estimate <= limit
    gas = stage_gas(st,sink,L,cfg,dt)
    Experiment.append_row(steps_file[],
        (;step=st.step+1,dt,theta,iteration=x.solves,result.niters,x.newton,x.gmres,
          predicted,x.predictions,x.relative,x.thermal,x.held,x.escaped,gas.node,gas.ratio,
          limit,eligible,estimate,defer,accepted=small && !predicted))
    defer
end

function forecast_hook(root)
    file,body = stage_source(root)
    for (pattern,change) in (
        "first_thermal = balance.first_thermal" =>
            "defer = Main.observe_line(st,sink,L,cfg,dt,θ,balance,result,previous,predicted)\n        first_thermal = balance.first_thermal",
        "if !small && previous" => "if !defer && !small && previous",
        "previous = (;field=fresh,defect)" =>
            "previous = (;field=fresh,defect,norm=max(balance.relative,balance.thermal))")
        count(pattern,body)==1 || error("Unexpected stage source")
        body = replace(body,pattern=>change)
    end
    Base.include_string(Titan.Trbdf2,body,file)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=6 && iseven(length(ARGS)) || error("Expected TABLES RUN PIN OUT ANCHOR STOP [...]")
    Threads.nthreads()==BLAS.get_num_threads()==1 || error("Use one thread")
    tables,root,pin,out = ARGS[1:4]
    cfg = load_config(joinpath(root,"config.toml"))
    cfg.solver.h2_iteration === :secant || error("Expected a secant archive")
    forecast_hook(root)
    mkdir(out)
    for i in 5:2:length(ARGS)
        a,b = parse.(Int,ARGS[i:i+1])
        Base.invokelatest(line_window,tables,root,pin,joinpath(out,string(a)),a,b)
    end
end
