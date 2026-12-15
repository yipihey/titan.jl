# Offline fixed-point experiment on pinned checkpoints. New revisions
# support a typed iteration control. The Run 56 and 60 revisions
# need the archived process-local hook.
# Usage: julia --project=SOLVER scripts/cloud_line_iteration.jl TABLES RUN PIN NEW_DIR STEP...
using Titan
using Titan.Trbdf2: H2Coupling, advance_step!
using Titan.H2Lines: H2MaterialField
using Titan.EnergyLedger: check_trbdf2_energy
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("replay_tables.jl")
include("verified_cloud.jl")

mutable struct LineHistory
    previous::Union{Nothing,H2MaterialField}
    defect::Vector{Float64}
    mixed::Bool
end
LineHistory() = LineHistory(nothing,Float64[],false)
const accelerate = Ref(false)
const steps_file = Ref("")
const run60_hook = Ref(false)

# Estimate a scalar correction from the last two signed defects in
# exactly the per-shell thermal units of the existing acceptance test.
# Minimize ||r + a*(r-r0)||₂. Never extrapolate a zero denominator.
function secant_weight(r,r0)
    top = bottom = 0.
    for j in eachindex(r,r0)
        d = r[j]-r0[j]
        top += d*r[j]
        bottom += d*d
    end
    iszero(bottom) ? 0. : -top/bottom
end

function propose_field(f,p,a)
    isfinite(a) && !iszero(a) || return f
    combine(x,y) = x + a*(x-y)
    β = combine.(f.β,p.β)
    J = combine.(f.J,p.J)
    # The material solve uses the absorbed power per mass. The ortho
    # fraction is just an initial guess for a converged local spin solve.
    absorbed = f.ρ .* combine.(f.absorbed ./ f.ρ,p.absorbed ./ p.ρ)
    all(x->0<=x<Inf,β) && all(x->0<=x<Inf,J) && all(isfinite,absorbed) || return f
    H2MaterialField(f.tables,β,J,f.ortho,f.ρ,absorbed)
end

function line_update!(h,st,sink,ws,dt,θ,b,f,limit,result,gm,timing=nothing)
    r = dt .* (diff(ws.luminosity) .- sink[:h2_volume] .* sink[:h2_loss]) ./
        (sink[:dm] .* sink[:cs].^2)
    abspeak,zone = findmax(abs,r)
    abspeak == b.thermal || error("Thermal scale mismatch")
    small = max(b.relative,b.thermal) <= limit
    # A mixed predictor can only propose an iterate. Require a final
    # solve with unmodified transfer coefficients before accepting.
    accept = small && !h.mixed
    a = accelerate[] && !small && h.previous!==nothing ? secant_weight(r,h.defect) : 0.
    next = iszero(a) ? f : propose_field(f,h.previous,a)
    row = (;step=st.step+1,trial=accelerate[],dt,theta=θ,
        iteration=b.solves,result.niters,gmres=gm,b.relative,b.thermal,zone,
        signed=r[zone],alpha=a,mixed_input=h.mixed,mixed_next=next!==f,accept)
    if timing!==nothing
        row = (;row...,timing...,radius_cm=st.r[zone+1],temperature_K=st.T[zone],
               mass_cs2=sink[:dm][zone]*sink[:cs][zone]^2,
               held_erg_s=sink[:h2_volume][zone]*sink[:h2_loss][zone],
               fresh_erg_s=diff(ws.luminosity)[zone])
    end
    Experiment.append_row(steps_file[],row)
    h.previous,h.defect,h.mixed = f,r,next!==f
    next,accept
end

# Keep the default stage, line search, rollback and ledger intact. Install
# an observation and proposal hook only in this process. No checkpoint output.
function install_line_trial(root)
    path = "src/solver/H2Coupling.jl"
    file = joinpath(pkgdir(Titan),path)
    digest = Experiment.digest(file)
    run60_hook[] = digest=="0eb9152229aecf09f533ebd62363d19008ee703e6fc193397be4b54ac3a3640b"
    digest==Experiment.digest(joinpath(root,"source",path)) &&
        (run60_hook[] || digest=="1a3cc630dc9e9fc9b277ae4d0ae7f0bd5e418b156376ef5ec5e97e77be1846ff") ||
        error("Expected Run 56 or 60 line solver")
    src = read(file,String)
    start = first(findfirst("function _solve_stage!(lines::H2Coupling",src))
    stop = first(findfirst("_with_budget(::Nothing",src))
    body = src[start:prevind(src,stop)]
    test = "if max(balance.relative,balance.thermal) <= cfg.solver.h2_coupling_tol"
    occursin(test,body) || error("Missing coupling test")
    body = replace(body,
        "niters = ncauchy = 0"=>"history = Main.LineHistory()\n    niters = ncauchy = 0",
        "coupled = _with_lines"=>"gm_before = nk.gmres_total\n        coupled = _with_lines",
        test=>"""field,accepted = Main.line_update!(history,st,sink,lines.ws,dt,θ,balance,field,
            cfg.solver.h2_coupling_tol,result,nk.gmres_total-gm_before)
        if accepted""")
    if run60_hook[]
        body = replace(body,
            "result = newton_solve!"=>"solve_start = time_ns()\n        result = newton_solve!",
            "niters += result.niters"=>"solve_s = (time_ns()-solve_start)*1e-9\n        niters += result.niters",
            "field = _transfer!(lines,sink,cfg,bc)"=>"transfer_start = time_ns()\n        field = _transfer!(lines,sink,cfg,bc)\n        transfer_s = (time_ns()-transfer_start)*1e-9",
            "nk.gmres_total-gm_before)"=>"nk.gmres_total-gm_before,(;solve_s,transfer_s))")
    end
    Base.include_string(Titan.Trbdf2,body,file)
end

const native_iteration = hasfield(Titan.SolverConfig,:h2_iteration)

function replay_lines(tables,root,pin,out,steps;solver_trial=false)
    solver_trial && !native_iteration && error("Solver comparisons require native iteration")
    checks = sort!(unique(vcat(steps.-1,steps)))
    verify_cloud_inputs(root,pin,checks)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    # Keep trial=false for Picard in both directions. Require the
    # archived method to reproduce the complete checkpoint.
    archived_secant = native_iteration && cfg.solver.h2_iteration === :secant
    archived_secant && solver_trial && error("Solver trials require a Picard archive")
    alternate = if native_iteration
        cfg.solver.h2_iteration in (:picard,:secant) || error("Unknown iteration")
        d = Titan.Config.config_to_dict(cfg)
        d["solver"]["h2_iteration"] = archived_secant ? "picard" : "secant"
        Titan.Config.config_from_dict(d)
    else
        cfg
    end
    rates = replay_tables(tables,root)
    steps_file[] = joinpath(mkdir(out),"iterations.csv")
    for k in steps
        before = archived_cloud_state(root,cfg,k-1)
        ref = archived_cloud_state(root,cfg,k)
        L = Experiment.check_layout(before,cfg)
        for trial in (archived_secant,!archived_secant)
            st,stage = copy(before),copy(before)
            nk = Titan.NewtonKrylov.NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
            lines = H2Coupling(rates,st.nz)
            accelerate[] = trial
            settings = trial == archived_secant ? cfg : alternate
            elapsed = @timed advance_step!(st,nk,settings,bc,L;lines,dt_cap=ref.dt,st_g_out=stage)
            res = elapsed.value
            res.ok && res.mode==:trbdf2 && st.step==k || error("No TR-BDF2 endpoint")
            matched = (st.time,st.time_lo)==(ref.time,ref.time_lo)
            exact = isequal(st,ref)
            if !trial && (solver_trial || archived_secant)
                # Retain the alternative Picard state, even on a retry.
                save_checkpoint(joinpath(out,"candidate-$k.h5"),st,settings)
            else
                trial != archived_secant || exact || error("Baseline replay diverged")
            end
            b = check_trbdf2_energy(before,stage,st,settings,bc,res.dt_used;h2=res.h2)
            delta(a,b) = matched ? maximum(abs.(a.-b)) : missing
            row = (;step=k,trial,matched,exact,time_s=st.time,time_lo_s=st.time_lo,
                dt=res.dt_used,gmres=nk.gmres_total,transfers=lines.transfers,
                midpoint=lines.midpoint.solves,endpoint=lines.endpoint.solves,
                rejections=st.ctrl.n_reject_newton-before.ctrl.n_reject_newton,
                res.niters,res.err_est,b.imbalance,res.h2.escaped_erg,centre_K=st.T[1],
                centre_rho=st.rho[1],centre_xH2=st.x_chem[2,1],max_dT=delta(st.T,ref.T),
                max_drho=delta(st.rho,ref.rho),max_dx=delta(st.x_chem,ref.x_chem),
                max_du=delta(st.u,ref.u),max_pop=delta(st.h2_pops,ref.h2_pops),
                wall_s=elapsed.time,compile_s=elapsed.compile_time,bytes=elapsed.bytes)
            if native_iteration || run60_hook[]
                for (name,stage_balance) in ((:midpoint,res.h2.midpoint),(:endpoint,res.h2.endpoint))
                    e = stage_balance
                    max(e.relative,e.thermal) <= settings.solver.h2_coupling_tol ||
                        error("Unclosed line field at step $k, $name")
                    closure = (;step=k,trial,stage=name,e.solves,e.held,e.escaped,e.relative,e.thermal)
                    if hasproperty(e,:thermal_zone)
                        closure = (;closure...,e.newton,e.gmres,e.predictions,e.first_thermal,e.thermal_zone)
                    end
                    Experiment.append_row(joinpath(out,"closure.csv"),closure)
                end
                if native_iteration
                    trial || lines.predictions == 0 || error("Control used prediction")
                    row = (;row...,predictions=lines.predictions)
                end
                trial && save_checkpoint(joinpath(out,"trial-$k.h5"),st,settings)
            end
            Experiment.append_row(joinpath(out,"comparison.csv"),row)
            println(row)
            flush(stdout)
        end
    end
    verify_cloud_inputs(root,pin,checks)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=5 || error("Expected TABLES RUN PIN NEW_DIR STEP [...]")
    native_iteration || install_line_trial(ARGS[2])
    solver_trial = last(ARGS)=="--solver-trial"
    steps = parse.(Int,solver_trial ? ARGS[5:end-1] : ARGS[5:end])
    isempty(steps) && error("Expected at least one step")
    Base.invokelatest(replay_lines,ARGS[1:4]...,steps;solver_trial)
end
