# Observe the last Newton residual and the subsequent zero-increment
# snapshot on exactly the same coupled stages. Run in a fresh process.
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh Julia process")
include("cloud_saved_stages.jl")
using SHA: sha256
using Titan.Residuals: idx_E, _resid_ws
using Titan.Constants: C_LIGHT

const trace_factor = parse(Float64,ARGS[5])
0 < trace_factor <= 1 || error("Only a control or tighter Newton solve")
const accepted_newton = Ref{Any}(nothing)
const stages = Dict{Float64,Vector{NamedTuple}}()

function observe_newton(st,nk,L,dt,theta,iteration,sc,residual,scale,weight,tol,cap,tr,reason)
    accepted_newton[] = (;dt,theta,iteration,tol,cap,tr,reason,energy=copy(st.E),
        thermal=copy(sc.rad_therm),mask=copy(nk.floor_mask),residual=copy(residual),
        scale=copy(scale),weight=copy(weight))
    nothing
end

function observe_stage(st,L,dt,theta,sink)
    a = accepted_newton[]
    a.dt==dt && a.theta==theta && a.energy==st.E || error("Newton state mismatch")
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    rows = NamedTuple[]
    for k in 1:st.nz, g in 1:L.ng
        i = (k-1)*L.neqn + idx_E(L,g)
        scaled(x) = a.weight[i]*abs(x)/(a.scale[i]>0 ? a.scale[i] : 1.)
        newton = a.residual[i]
        reported = sink[:residual][i]
        coefficient = C_LIGHT*w.kap_E[g,k]
        absorb = coefficient*w.Eθ[g,k]
        emit = w.emiss[g,k]
        push!(rows,(;shell=k,group=g,theta,dt,a.iteration,a.tol,a.cap,a.tr,a.reason,
            thermal=a.thermal[k],mask=a.mask[i],scale=a.scale[i],weight=a.weight[i],
            newton,reported,merit=scaled(newton),snapshot_merit=scaled(reported),
            mass=w.dmθ[k],energy=w.Eθ[g,k],coefficient,absorb,emit))
    end
    stages[theta] = rows
    nothing
end

function instrument()
    root = joinpath(pkgdir(Titan),"src","solver")
    function body(file,sha,lines)
        source = read(joinpath(root,file),String)
        bytes2hex(sha256(source))==sha || error("Need the Run 57 solver for $file")
        join(split(source,'\n')[lines],"\n")
    end
    src = body("NewtonKrylov.jl","a2e0c9d4702e22afa5bc983eeca52ca800cc3e832469c12299a7e31b69c984b7",288:1174)
    hook = "Main.observe_newton(st,nk,L,dt,θ,it,sc_it,"
    fallback = "return (converged = true, niters = it, dmax = min"
    normal = "return (converged = true, niters = it, dmax = (qs_conv"
    count(normal,src)==count(fallback,src)==1 || error("Changed convergence exits")
    code = replace(src,
        "tol    = cfg.solver.newton_tol"=>"tol    = cfg.solver.newton_tol * Main.trace_factor",
        fallback=>hook*"nk.R0,row_mer,w_row,tol,max(0.5*tol,1.e-10),trueres,:fallback)\n"*fallback,
        normal=>hook*"nk.R_try,row_mer,w_fin,tol,tr_cap,tr_f,step_conv ? :step : qs_conv ? :qs : :rescue)\n"*normal)
    Base.include_string(Titan.NewtonKrylov,code,"trace_newton")
    src = body("H2Coupling.jl","e0b99754b387378e4a8915c595753f1d456a57d2351c1568aa217f6250effd2c",211:243)
    marker = "_accept_ir!(st,old,sink,θ)"
    count(marker,src)==1 || error("Missing line acceptance")
    Base.include_string(Titan.Trbdf2,replace(src,marker=>"Main.observe_stage(st,L,dt,θ,sink)\n"*marker),"trace_coupling")
end

function replay(lit,root,pin,out,steps)
    inputs = sort!(unique(vcat(steps.-1,steps)))
    verify_cloud_inputs(root,pin,inputs)
    tables = replay_tables(lit,root)
    mkdir(out)
    for k in steps
        empty!(stages)
        dir = joinpath(out,string(k))
        # The sensitivity uses a process-local tolerance. Never use
        # the resulting states as restart inputs.
        limit = trace_factor==1 ? nothing : 1
        refine_cloud_step(tables,root,dir,k,[1];save_stage=true,radiation=true,sensitivity_limit=limit)
        b = load_checkpoint(joinpath(dir,"bins-1.h5"))[1]
        for (theta,part) in ((0.5,GAMMA),(1.,C2))
            rows = stages[theta]
            length(rows)==b.nz*b.ngroups && rows[1].dt==part*b.dt || error("Unmatched stage")
            open(joinpath(dir,theta==1 ? "bdf.csv" : "tr.csv"),"w") do io
                println(io,join(keys(first(rows)),','))
                for row in rows
                    println(io,join(values(row),','))
                end
            end
        end
    end
    verify_cloud_inputs(root,pin,inputs)
end

instrument()
Base.invokelatest(replay,ARGS[1:4]...,parse.(Int,ARGS[6:end]))
