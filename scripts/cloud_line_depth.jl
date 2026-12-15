# Offline two-direction H₂ predictor. The transfer, final unmixed
# verification, timestepper and budgets remain those of the pinned code.
include("cloud_line_window.jl")
include("cloud_gas_rows.jl")
using LinearAlgebra: BLAS, norm

function depth_weights(r,p,q)
    # Solve the overdetermined least-squares problem directly. Use Julia's
    # pivoted QR rank estimate instead of forming normal equations.
    direction = hcat(r.-p,p.-q)
    a,b = direction \ (-r)
    a,b,norm(r+direction*[a,b])
end

function depth_field(f,p,q,a,b)
    isfinite(a) && isfinite(b) && !iszero(b) || return nothing
    mix(x,y,z) = x + a*(x-y) + b*(y-z)
    β = mix.(f.β,p.β,q.β)
    J = mix.(f.J,p.J,q.J)
    absorbed = f.ρ .* mix.(f.absorbed ./ f.ρ,p.absorbed ./ p.ρ,q.absorbed ./ q.ρ)
    all(x->0<=x<Inf,β) && all(x->0<=x<Inf,J) && all(isfinite,absorbed) || return nothing
    H2MaterialField(f.tables,β,J,f.ortho,f.ρ,absorbed)
end

function depth_update(st,sink,L,cfg,dt,theta,x,result,previous,older,predicted,field,r)
    limit = cfg.solver.h2_coupling_tol
    small = max(x.thermal,x.relative) <= limit
    eligible = !small && previous !== nothing && x.solves+2 <= cfg.solver.newton_max_iter
    next = field
    depth = 0
    a = b = 0.
    projected = norm(r)
    if eligible
        if accelerate[] && older !== nothing
            u,v,residual = depth_weights(r,previous.defect,older.defect)
            proposal = depth_field(field,previous.field,older.field,u,v)
            if proposal !== nothing
                a,b,projected = u,v,residual
                next = proposal
                depth = 2
            end
        end
        if depth==0
            u = Titan.Trbdf2._line_secant_weight(r,previous.defect)
            next = Titan.Trbdf2._line_prediction(field,previous.field,u)
            if next !== field
                a,projected = u,norm(r+u*(r-previous.defect))
                depth = 1
            end
        end
    end
    gas = stage_gas(st,sink,L,cfg,dt)
    folder = dirname(steps_file[])
    Experiment.append_row(joinpath(folder,"depth.csv"),
        (;step=st.step+1,dt,theta,iteration=x.solves,result.niters,x.newton,x.gmres,predicted,
          x.predictions,x.relative,x.thermal,x.thermal_zone,x.held,x.escaped,gas.node,gas.ratio,
          eligible,depth,a,b,projected,accepted=small && !predicted))
    open(joinpath(folder,"defects.csv"),"a") do io
        println(io,join(r,','))
    end
    next
end

function install_depth(root)
    file,body = stage_source(root)
    for (pattern,change) in (
        "previous = nothing"=>"previous = older = nothing",
        "first_thermal = balance.first_thermal"=>
            """next = Main.depth_update(st,sink,L,cfg,dt,θ,balance,result,previous,older,predicted,field,defect)
            first_thermal = balance.first_thermal""",
        "weight = _line_secant_weight(defect,previous.defect)"=>"",
        "field = _line_prediction(fresh,previous.field,weight)"=>"field = next",
        "previous = (;field=fresh,defect)"=>"older,previous = previous,(;field=fresh,defect)")
        count(pattern,body)==1 || error("Unexpected stage source")
        body = replace(body,pattern=>change)
    end
    Base.include_string(Titan.Trbdf2,body,file)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==6 || error("Expected TABLES RUN PIN OUT ANCHOR STOP")
    Threads.nthreads()==BLAS.get_num_threads()==1 || error("Use one thread")
    load_config(joinpath(ARGS[2],"config.toml")).solver.h2_iteration===:secant ||
        error("Expected a secant archive")
    install_depth(ARGS[2])
    Base.invokelatest(line_window,ARGS[1:4]...,parse.(Int,ARGS[5:6])...)
end
