# Observe the last Newton residual and the subsequent zero-increment
# snapshot on exactly the same coupled stages. Run in a fresh process.
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh Julia process")
include("cloud_saved_stages.jl")
using SHA: sha256
using Titan.Residuals: idx_E, idx_x, _resid_ws
using Titan.PrimordialNet: I_HP, I_HEP, I_HEPP, I_DP, I_HD
using Titan.Constants: C_LIGHT
include("cloud_group_trial.jl")
const guarded = last(ARGS)=="--guarded"
const paired = guarded || last(ARGS)=="--paired"
const trace_ions = last(ARGS)=="--ions"
const species_names = (:Hp,:H2,:Hep,:Hepp,:Dp,:HD)
const species_ids = trace_ions ? (I_HP,I_H2,I_HEP,I_HEPP,I_DP,I_HD) : (I_H2,I_HD)
const apply_group_trial = Ref(false)

const trace_factor = parse(Float64,ARGS[5])
0 < trace_factor <= 1 || error("Only a control or tighter Newton solve")
const accepted_newton = Ref{Any}(nothing)
const stages = Dict{Float64,Vector{NamedTuple}}()
const species_stages = Dict{Float64,Vector{NamedTuple}}()

function observe_newton(st,nk,L,dt,theta,iteration,sc,residual,scale,weight,tol,cap,tr,reason)
    accepted_newton[] = (;dt,theta,iteration,tol,cap,tr,reason,energy=copy(st.E),
        thermal=copy(sc.rad_therm),mask=copy(nk.floor_mask),residual=copy(residual),
        x=copy(st.x_chem),scale=copy(scale),weight=copy(weight))
    nothing
end

function observe_stage(st,L,dt,theta,sink)
    a = accepted_newton[]
    a.dt==dt && a.theta==theta && a.energy==st.E && a.x==st.x_chem || error("Newton state mismatch")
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
            mass=w.dmθ[k],energy=w.Eθ[g,k],coefficient,absorb,emit,cs=sink[:cs][k]))
    end
    stages[theta] = rows
    if L.ns >= I_HD
        molecules = NamedTuple[]
        for k in 1:st.nz, s in species_ids
            i = (k-1)*L.neqn + idx_x(L,s)
            w.dx_dt[I_H2,k]==sink[:dxH2_dt][k] || error("Stale chemical rates")
            newton = a.residual[i]
            reported = sink[:residual][i]
            scale = a.scale[i]
            weight = a.weight[i]
            push!(molecules,(;shell=k,species=species_names[s],theta,dt,
                a.iteration,a.tol,a.cap,a.tr,a.reason,mask=a.mask[i],scale,weight,
                newton,reported,merit=weight*abs(newton)/(scale>0 ? scale : 1.),
                snapshot_merit=weight*abs(reported)/(scale>0 ? scale : 1.),
                mass=w.dmθ[k],new_mass=w.dmn[k],x=st.x_chem[s,k],chem_g_s=w.dmθ[k]*w.dx_dt[s,k]))
        end
        species_stages[theta] = molecules
    end
    nothing
end

function instrument()
    root = joinpath(pkgdir(Titan),"src","solver")
    function body(file,sha,lines)
        source = read(joinpath(root,file),String)
        bytes2hex(sha256(source))==sha || error("Unrecognized solver revision for $file")
        join(split(source,'\n')[lines],"\n")
    end
    src = body("NewtonKrylov.jl","a2e0c9d4702e22afa5bc983eeca52ca800cc3e832469c12299a7e31b69c984b7",288:1174)
    hook = "Main.observe_newton(st,nk,L,dt,θ,it,sc_it,"
    fallback = "return (converged = true, niters = it, dmax = min"
    normal = "return (converged = true, niters = it, dmax = (qs_conv"
    count(normal,src)==count(fallback,src)==1 || error("Changed convergence exits")
    correction = paired ? """
        if Main.apply_group_trial[] && step_conv && u_grid_prescribed===nothing
            w_fin,tr_f,dmax_acc = Main.test_groups!(st,old,nk,cfg,bc,L,dt,θ,sc_it,
                row_mer,w_fin,trace_x_weight,tol,tr_cap,tr_f,dmax_acc,it,Main.guarded)
        end
        """ : ""
    code = replace(src,
        "tol    = cfg.solver.newton_tol"=>"tol    = cfg.solver.newton_tol * Main.trace_factor",
        fallback=>hook*"nk.R0,row_mer,w_row,tol,max(0.5*tol,1.e-10),trueres,:fallback)\n"*fallback,
        normal=>correction*hook*"nk.R_try,row_mer,w_fin,tol,tr_cap,tr_f,step_conv ? :step : qs_conv ? :qs : :rescue)\n"*normal)
    Base.include_string(Titan.NewtonKrylov,code,"trace_newton")
    src = if isdefined(Titan.Trbdf2,:_line_secant_weight)
        body("H2Coupling.jl","c41d0df58ea8d2d8d25b31ad9d1528ed627b749b4b416abbdc05819208de0730",272:279)
    elseif isdefined(Titan.Trbdf2,:_finish_ir!)
        body("H2Coupling.jl","0eb9152229aecf09f533ebd62363d19008ee703e6fc193397be4b54ac3a3640b",236:243)
    else
        body("H2Coupling.jl","e0b99754b387378e4a8915c595753f1d456a57d2351c1568aa217f6250effd2c",211:243)
    end
    marker = "_accept_ir!(st,old,sink,θ)"
    count(marker,src)==1 || error("Missing line acceptance")
    Base.include_string(Titan.Trbdf2,replace(src,marker=>"Main.observe_stage(st,L,dt,θ,sink)\n"*marker),"trace_coupling")
end

function replay(lit,root,pin,out,steps)
    inputs = sort!(unique(vcat(steps.-1,steps)))
    verify_cloud_inputs(root,pin,inputs)
    tables = replay_tables(lit,root)
    mkdir(out)
    for k in steps, arm in (paired ? ("control","trial") : ("",))
        apply_group_trial[] = arm=="trial"
        empty!(corrections)
        empty!(stages)
        empty!(species_stages)
        dir = joinpath(out,arm,string(k))
        mkpath(dirname(dir))
        # The sensitivity uses a process-local tolerance. Never use
        # the resulting states as restart inputs.
        limit = trace_factor==1 && !apply_group_trial[] ? nothing : 1
        refine_cloud_step(tables,root,dir,k,[1];save_stage=true,radiation=true,sensitivity_limit=limit,
                          stage_records=paired)
        for row in corrections
            Experiment.append_row(joinpath(dir,"corrections.csv"),row)
        end
        b = load_checkpoint(joinpath(dir,"bins-1.h5"))[1]
        for (theta,part) in ((0.5,GAMMA),(1.,C2))
            stem = theta==1 ? "bdf" : "tr"
            for (data,suffix,n) in ((stages,"",b.ngroups),(species_stages,"-species",length(species_ids)))
                isempty(data) && data===species_stages && continue
                rows = data[theta]
                length(rows)==b.nz*n && rows[1].dt==part*b.dt || error("Unmatched stage")
                open(joinpath(dir,stem*suffix*".csv"),"w") do io
                    println(io,join(keys(first(rows)),','))
                    for row in rows
                        println(io,join(values(row),','))
                    end
                end
            end
        end
    end
    verify_cloud_inputs(root,pin,inputs)
end

paired && trace_factor!=1 && error("Use unchanged tolerance with --paired")
instrument()
Base.invokelatest(replay,ARGS[1:4]...,parse.(Int,paired || trace_ions ? ARGS[6:end-1] : ARGS[6:end]))
