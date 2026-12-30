"""Filesystem adapter for the ABN02 experiments. No physics switches live here."""
module Experiment
using Titan
using Titan.Residuals, Titan.NewtonKrylov, Titan.Trbdf2, Titan.EnergyLedger
using Titan.ExplorerFrame, Titan.Gravity, Titan.StellarDiagnostics
using Titan.MeshMotion: zone_volume
using Titan.Residuals: idx_E
using Titan.Trbdf2: GAMMA, B_BDF, C2
using Printf, TOML, SHA
using LinearAlgebra: BLAS

digest(file) = open(io -> bytes2hex(sha256(io)), file)
function atomic(path, data)
    open(path * ".tmp", "w") do io
        write(io, data)
    end
    Base.Filesystem.rename(path * ".tmp", path)
end
toml(path, data) = atomic(path, sprint(io -> TOML.print(io, data; sorted=true)))

# Store the complete boundary, including every tabulated halo moment.
function boundary_dict(bc)
    d = Dict{String,Any}()
    for name in fieldnames(BoundarySpec)
        v = getfield(bc, name)
        v === nothing && continue
        d[string(name)] = v isa Symbol ? string(v) : v isa ExternalHalo ?
            Dict(string(k)=>getfield(v,k) for k in fieldnames(ExternalHalo)) : v
    end
    d
end
function read_boundary(path)
    d = TOML.parsefile(path)
    kw = Dict{Symbol,Any}()
    for (key, value) in d
        k = Symbol(key)
        kw[k] = k == :ext_halo ? ExternalHalo((value[string(f)] for f in fieldnames(ExternalHalo))...) :
            fieldtype(BoundarySpec,k) == Symbol ? Symbol(value) : value
    end
    BoundarySpec(;kw...)
end

# --compiled-modules=existing can choose either path on successive launches.
# Read the loader's record for this process. A cache can appear on disk
# while this worker is running. Julia 1.10–1.12 keep this under require_lock.
function titan_load_mode()
    id = Base.PkgId(Titan)
    Base.in_sysimage(id) && return "sysimage"
    path = lock(Base.require_lock) do
        Base.pkgorigins[id].cachepath
    end
    isnothing(path) && return "source"
    Base.JLOptions().use_pkgimages == 0 ? "module_cache" : "package_image"
end

# Capture the actual numerical worker. Julia launchers and wrappers can
# supply different optimization levels under the same version and PATH.
function runtime_signature()
    opts = Base.JLOptions()
    Dict{String,Any}("julia"=>string(VERSION), "machine"=>Sys.MACHINE, "cpu"=>Sys.CPU_NAME,
        "threads"=>Threads.nthreads(), "blas_threads"=>BLAS.get_num_threads(),
        "blas"=>string(BLAS.get_config()), "opt_level"=>Int(opts.opt_level),
        "opt_level_min"=>Int(opts.opt_level_min), "fast_math"=>Int(opts.fast_math),
        "can_inline"=>Int(opts.can_inline), "titan_load_mode"=>titan_load_mode())
end

function check_runtime(record)
    previous = get(record,"runtime",nothing)
    isnothing(previous) && error("Checkpoint lacks a recorded runtime. Use branch for a new experiment.")
    for (name,value) in runtime_signature()
        get(previous,name,nothing) == value ||
            error("Runtime differs for $name. Restore the original settings or use branch.")
    end
end

function checkpoint(dir, st, cfg)
    name = @sprintf("ck_%09d.h5", st.step)
    file = joinpath(dir,"ck",name)
    if isfile(file)
        s,c = load_checkpoint(file)
        isequal(s,st) && c == cfg || error("Refusing to overwrite $file")
    else
        save_checkpoint(file,st,cfg)
    end
    record = Dict("step"=>st.step, "file"=>name, "sha256"=>digest(file), "runtime"=>runtime_signature(),
        "boundary"=>digest(joinpath(dir,"boundary.toml")), "config"=>digest(joinpath(dir,"config.toml")))
    toml(joinpath(dir,"latest.toml"),record)
    name
end

function restore(dir;exact_runtime=false)
    record = TOML.parsefile(joinpath(dir,"latest.toml"))
    exact_runtime && check_runtime(record)
    file = joinpath(dir,"ck",record["file"])
    digest(file) == record["sha256"] || error("Checkpoint checksum mismatch")
    for k in ("boundary","config")
        digest(joinpath(dir,k*".toml")) == record[k] || error("Changed $k. Resume refused.")
    end
    st,cfg = load_checkpoint(file)
    st.step == record["step"] && cfg == load_config(joinpath(dir,"config.toml")) ||
        error("Checkpoint metadata mismatch")
    (;st,cfg,bc=read_boundary(joinpath(dir,"boundary.toml")))
end

function check_layout(st,cfg)
    L = EqLayout(cfg)
    n = st.nz
    n >= 2 && (L.ng,L.ns,L.ny) == (st.ngroups,st.nspecies,st.nnuc) &&
        size(st.E)==(L.ng,n) && size(st.F)==(L.ng,n+1) &&
        size(st.x_chem)==(L.ns,n) && size(st.Y_nuc)==(L.ny,n) &&
        size(st.ir_history)==Titan.State.ir_shape(n,cfg) &&
        size(st.h2_pops)==(st.nh2lev,n) &&
        all(v->length(v)==n+1,(st.r,st.u,st.w,st.m)) &&
        length(st.rho)==length(st.T)==n || error("Incompatible state layout")
    all(>(0), diff(st.r)) && all(>(0), st.rho) && all(>(0), st.T) ||
        error("Invalid cell geometry, density or temperature")
    L
end

include("references.jl")
include("h2_inputs.jl")
include("cia_inputs.jl")
include("milestones.jl")

function with_tolerance(cfg,rtol)
    if rtol > 0
        d = Titan.Config.config_to_dict(cfg)
        d["solver"]["dterr_rtol"] = rtol
        cfg = Titan.Config.config_from_dict(d)
    end
    cfg
end

function branch(parent,rtol)
    st,cfg,bc = restore(parent)
    (;st,cfg=with_tolerance(cfg,rtol),bc)
end

function trim_csv(file, step)
    isfile(file) || return
    lines = readlines(file)
    isempty(lines) && return
    kept = [first(lines)]
    for line in Iterators.drop(lines,1)
        value = tryparse(Float64,first(split(line,',';limit=2)))
        value !== nothing && isinteger(value) && 0 <= value <= step && push!(kept,line)
    end
    atomic(file,join(kept,"\n")*"\n")
end
function append_row(path, row)
    new = !isfile(path) || filesize(path)==0
    open(path,"a") do io
        new && println(io, join(keys(row),","))
        println(io,join(values(row),","))
    end
end

# Keep the row width of histories started before first-refresh diagnostics.
function stage_history(path)
    extended = !isfile(path) || filesize(path)==0 ||
               endswith(readline(path),",first_relative,first_thermal_zone")
    (;path,extended)
end

function append_h2_stage(history,step,stage,b)
    row = (;step,stage,b.solves,held_erg_s=b.held,escaped_erg_s=b.escaped,
           b.relative,b.thermal,b.newton,b.gmres,b.predictions,b.first_thermal,b.thermal_zone)
    append_row(history.path,history.extended ? (;row...,b.first_relative,b.first_thermal_zone) : row)
end

"""Unscaled continuum equation errors in a successful coupled H₂ step.

Integrate signed power residuals with the physical quadrature. Also sum
their magnitudes before cancellation and find the shell where this sum
is largest relative to all radiation present there at the endpoint.
The refresh already evaluated these equations. No new solve is needed.
"""
function radiation_budget(st,L,lines,res)
    res.ok && res.mode in (:trbdf2,:be,:be_fallback) || error("Expected an accepted step")
    tr = res.mode === :trbdf2
    n = (st.nz+1)*L.neqn
    en, mid = lines.endpoint_rows, lines.midpoint_rows
    L.ng > 0 && length(en)==n && (!tr || length(mid)==n) || error("Missing stage rows")
    dt = res.dt_used
    h1 = dt*GAMMA*(1+B_BDF)
    h2 = tr ? dt*C2 : dt
    centre = signed = absolute = 0.0
    peak = nothing
    for k in 1:st.nz
        # Spectral coupling requires spherical geometry. Storage in the
        # residual uses the new volume, including on moving meshes.
        volume = zone_volume(st.r[k],st.r[k+1],true)
        energy = volume*sum(view(st.E,:,k))
        gross = largest = 0.0
        group = 1
        for g in 1:L.ng
            i = (k-1)*L.neqn + idx_E(L,g)
            a = tr ? h1*mid[i] : 0.0
            b = h2*en[i]
            k==1 && g==1 && (centre = a+b)
            signed += a+b
            size_erg = abs(a)+abs(b)
            gross += size_erg
            if size_erg > largest
                largest, group = size_erg, g
            end
        end
        isfinite(gross) && 0 <= energy < Inf || error("Invalid radiation budget at shell $k")
        absolute += gross
        # Empty shells with no residual have no measurable ratio.
        iszero(energy) && iszero(gross) && continue
        relative = gross/energy
        if isnothing(peak) || relative > peak.relative
            peak = (;shell=k,group,relative,gross_erg=gross,energy_erg=energy)
        end
    end
    if isnothing(peak)
        peak = (;shell=missing,group=missing,relative=missing,gross_erg=missing,energy_erg=missing)
    end
    (;step=st.step,dt_s=dt,centre_group1_erg=centre,signed_erg=signed,absolute_erg=absolute,peak...)
end

function observe(dir,st,cfg,bc,L,rec,lines)
    # A single residual evaluation feeds both the CSV and binary frames.
    frame = explorer_frame(st,cfg;bc,L,lines,sink=rec.sink)
    record_frame!(rec,st,cfg;bc,L,frame)
    scalars = NamedTuple{Tuple(Symbol.(frame.scal_names))}(Tuple(frame.scalars))
    append_row(joinpath(dir,"diagnostics.csv"),scalars)
    milestones!(dir,st,cfg,scalars)
    scalars
end

function initialize(dir,prob)
    save_config(joinpath(dir,"config.toml"),prob.cfg)
    toml(joinpath(dir,"boundary.toml"),boundary_dict(prob.bc))
end

# Analysis scripts may include this module against archived solver projects.
if isdefined(Titan.State,:step_clock)
    using Titan.State: before_target, target_cap
else
    # A recorded retry must keep the output policy of the archived
    # solver, even when the replay script lives in a newer checkout.
    policy = joinpath(pkgdir(Titan), "src", "solver", "TargetTime.jl")
    if isfile(policy)
        include(policy)
    end
end

function run(dir, prob, steps, wall, every, snap, until; dt_cap=Inf, stage_observer=nothing, lines=nothing)
    st,cfg,bc = prob
    Trbdf2.check_h2_mode(st,cfg,lines)
    L = check_layout(st,cfg)
    nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    ck = checkpoint(dir,st,cfg)
    for name in ("solver","diagnostics","conservation","h2_stages","radiation_budget","radiation_midpoints","step_errors")
        trim_csv(joinpath(dir,name*".csv"),st.step)
    end
    stages = stage_history(joinpath(dir,"h2_stages.csv"))
    solver_file = joinpath(dir,"solver.csv")
    # Preserve the existing column count on restart of a legacy ledger.
    record_memory = !isfile(solver_file) || filesize(solver_file)==0 ||
        endswith(readline(solver_file),",step_allocated_bytes,step_gc_s,process_peak_rss_bytes")
    # A crash may leave frames and milestone records ahead of the durable step.
    milestone_dir = joinpath(dir,"milestones")
    if isdir(milestone_dir)
        for file in readdir(milestone_dir;join=true)
            endswith(file,".h5") || continue
            saved,_ = load_checkpoint(file)
            saved.step > st.step && mv(file,file*".ahead-"*string(time_ns()))
        end
    end
    rec = recorder_open(joinpath(dir,"export");restart_step=st.step)
    status = Dict{String,Any}("pid"=>getpid(), "nz"=>st.nz,
        "convection_enabled"=>cfg.convection.enabled,
        "h2_cooling"=>(lines !== nothing ? "coupled" : cfg.microphysics.kinetics == :primordial_coupled ? "analytic" : "off"),
        "h2_ali_requested"=>cfg.microphysics.include_h2_ali, "h2_ali_coupled"=>(lines !== nothing),
        "h2_spectrum"=>string(cfg.microphysics.h2_spectrum),
        "h2_cia"=>!isempty(cfg.microphysics.cia_tables_sha256))
    function report(reason)
        if lines !== nothing
            status["h2_transfers_this_process"] = lines.transfers
            status["h2_reuses_this_process"] = lines.reuses
            status["h2_iteration"] = string(cfg.solver.h2_iteration)
            status["h2_opaque_core"] = cfg.solver.h2_opaque_core
            status["h2_local_start"] = cfg.solver.h2_local_start
            status["h2_predictions_this_process"] = lines.predictions
            if cfg.solver.correct_thermal_groups
                status["thermal_trials_this_process"] = lines.thermal_trials
                status["thermal_accepted_this_process"] = lines.thermal_accepted
            end
        end
        merge!(status,Dict("state"=>reason,"step"=>st.step,"time_s"=>st.time,"time_lo_s"=>st.time_lo,"dt_next_s"=>st.dt_next,
            "checkpoint"=>ck,"updated"=>time(),"T_c"=>st.T[1],"rho_c"=>st.rho[1]))
        toml(joinpath(dir,"status.toml"),status)
    end
    function snapshot()
        s = observe(dir,st,cfg,bc,L,rec,lines)
        for k in (:M_hydrostatic,:R_hydrostatic,:M_surface,:R_surface,:R_accretion_shock,:r_ph,:L_nuc)
            status[string(k)] = s[k]
        end
        status["snapshot_step"] = st.step
    end
    report("running")
    if isempty(rec.frames)
        snapshot()
    else
        last = rec.frames[end].s
        status["snapshot_step"] = Int(last[1])
        for key in ("M_hydrostatic","R_hydrostatic","M_surface","R_surface","R_accretion_shock","r_ph","L_nuc")
            i = findfirst(==(key), rec.scal)
            i === nothing || (status[key] = last[i])
        end
    end
    # Resumed histories keep their original column count.
    error_path = joinpath(dir,"step_errors.csv")
    log_material_peak = !isfile(error_path) || filesize(error_path)==0 ||
                        endswith(readline(error_path),",material_value")
    prev,stage = copy(st),copy(st)
    target = Float64(min(until,cfg.solver.t_stop))
    stop = st.step + steps
    started = time()
    reason = "step_budget"
    while st.step < stop && before_target(st,target)
        if time()-started >= wall
            reason = "wall_budget"
            break
        end
        copyto!(prev,st)
        gm = nk.gmres_total
        if lines !== nothing
            transfers,reuses = lines.transfers,lines.reuses
        end
        midpoint_log = NamedTuple[]
        error_log = NamedTuple[]
        timing = @timed advance_step!(st,nk,cfg,bc,L;lines,dt_cap,target,st_g_out=stage,midpoint_log,error_log,log_material_peak)
        res = timing.value
        for (i,check) in enumerate(midpoint_log)
            append_row(joinpath(dir,"radiation_midpoints.csv"),(;step=prev.step+1,check=i,check...))
        end
        status["rejected_radiation"] = count(c->c.retry,midpoint_log)
        for (i,check) in enumerate(error_log)
            append_row(error_path,(;step=prev.step+1,check=i,check...))
        end
        elapsed = timing.time
        status["step_allocated_bytes"] = timing.bytes
        status["step_gc_s"] = timing.gctime
        status["process_peak_rss_bytes"] = Int(Sys.maxrss())
        if !res.ok
            status["failure_mode"] = string(res.mode)
            status["attempt_dt_s"] = res.dt_used
            status["attempt_error"] = res.err_est
            copyto!(st,prev)
            ck = checkpoint(dir,st,cfg)
            report("failed")
            error("Step failed: $(res.mode), dt=$(res.dt_used)")
        end
        rn = st.ctrl.n_reject_newton-prev.ctrl.n_reject_newton
        re = st.ctrl.n_reject_err-prev.ctrl.n_reject_err
        row = (;step=st.step, time_s=st.time, dt_s=res.dt_used, mode=string(res.mode),
            next_limiter=string(st.dt_next==cfg.solver.dt_min ? :minimum :
                st.dt_next==cfg.solver.dt_max ? :maximum : nk.next_limiter),
            newton=res.niters, gmres=nk.gmres_total-gm, error_estimate=res.err_est,
            rejected_newton=rn,rejected_error=re,wall_s=elapsed)
        if lines !== nothing
            row = (;row...,h2_transfers=lines.transfers-transfers,h2_reuses=lines.reuses-reuses)
        end
        row = (;row..., time_lo_s=st.time_lo)
        if record_memory
            row = (;row..., step_allocated_bytes=timing.bytes, step_gc_s=timing.gctime,
                   process_peak_rss_bytes=status["process_peak_rss_bytes"])
        end
        append_row(solver_file,row)
        for k in keys(row)
            status[string(k)] = row[k]
        end
        append_perf!(rec,st.step,st.time,res.dt_used,elapsed,res.mode,res.niters,res.err_est,rn,re,st.rho[1],st.T[1],st.time_lo)
        h2 = get(res,:h2,nothing)
        if h2 !== nothing
            append_row(joinpath(dir,"radiation_budget.csv"),radiation_budget(st,L,lines,res))
            for (label,b) in ((:midpoint,h2.midpoint),(:endpoint,h2.endpoint))
                b === nothing && continue
                append_h2_stage(stages,st.step,label,b)
            end
        end
        ledger = res.mode == :trbdf2 ? check_trbdf2_energy(prev,stage,st,cfg,bc,res.dt_used;h2) :
            check_step_energy(prev,st,cfg,bc,res.dt_used,cfg.solver.integrator==:be ? cfg.solver.theta_be : 1.0;h2)
        if stage_observer !== nothing && res.mode == :trbdf2
            stage_observer(prev,stage,st,res.dt_used)
        end
        budget = (;step=st.step,ledger.dE_tot,ledger.flux_work,ledger.src_net,ledger.imbalance,ledger.rel_imbalance)
        if h2 !== nothing
            budget = (;budget...,h2_escaped_erg=h2.escaped_erg,h2_held_erg=h2.held_erg)
        end
        append_row(joinpath(dir,"conservation.csv"),budget)
        status["relative_energy_imbalance"] = ledger.rel_imbalance
        snap > 0 && st.step % snap == 0 && snapshot()
        if st.step % every == 0
            ck = checkpoint(dir,st,cfg)
        end
        report("running")
        println("step=$(st.step) t=$(st.time) t_lo=$(st.time_lo) dt=$(st.dt) nit=$(res.niters) energy=$(ledger.rel_imbalance)")
        flush(stdout)
    end
    ck = checkpoint(dir,st,cfg)
    rec.frames[end].s[1] < st.step && snapshot()
    report(before_target(st,target) ? reason : "target")
end

# Only widen the numerical representation of a fresh state or an independent
# branch. The saved IR low word is part of the physical energy. Never clear it.
function widen_storage(prob,exchange,density;atomic_lines=false)
    (;st,cfg) = prob
    Titan.State.check_ir_storage(st,cfg)
    Titan.State.check_density_storage(st,cfg)
    d = Titan.Config.config_to_dict(cfg)
    if atomic_lines
        exchange = true
        d["solver"]["correct_thermal_groups"] = true
        d["solver"]["compensated_atomic_lines"] = true
    end
    exchange && (d["radiation"]["compensated_exchange"] = true)
    density && (d["hydro"]["compensated_density"] = true)
    settings = Titan.Config.config_from_dict(d)
    trial = copy(st)
    if exchange && !cfg.radiation.compensated_exchange
        trial.E_lo = zeros(Titan.State.energy_shape(st.nz,settings))
        trial.E_lo[1,:] .= st.ir_lo
    end
    if density && !cfg.hydro.compensated_density
        trial.rho_lo = zeros(Titan.State.density_length(st.nz,settings))
    end
    Titan.State.check_ir_storage(trial,settings)
    Titan.State.check_density_storage(trial,settings)
    (;prob...,st=trial,cfg=settings)
end

function main(args)
    # Retain the legacy positional interface for archived replay commands.
    options = String[]
    while !isempty(args) && startswith(last(args),"--")
        push!(options,last(args))
        args = args[1:end-1]
    end
    opaque_core = "--h2-opaque-core" in options
    balanced = "--balanced-isotopes" in options
    exchange = "--compensated-exchange" in options
    atomic_lines = "--compensated-atomic-lines" in options
    density = "--compensated-density" in options
    function option(prefix,default,parse_value)
        matches = filter(startswith(prefix),options)
        isempty(matches) && return (default,false)
        return parse_value(chopprefix(only(matches),prefix)),true
    end
    count_option(prefix,default) = option(prefix,default,s->parse(Int,s))
    ir_rings,has_rings = count_option("--ir-rings=",1)
    bisect_log,has_splits = count_option("--bisect-log=",0)
    refine_log,has_refine = option("--refine-log=",nothing,s->Tuple(parse.(Int,split(s,','))))
    chemistry_factor,has_chemistry = option("--chemistry-rtol-factor=",nothing,s->parse(Float64,s))
    length(options)==opaque_core+balanced+exchange+density+atomic_lines+has_rings+has_splits+has_refine+has_chemistry ||
        error("Unknown or repeated experiment option")
    exchange |= atomic_lines
    action,dir,source,nz,rtol,mode,inner,steps,wall,every,snap,until = args
    has_chemistry && action=="resume" && error("Change chemistry tolerance on a branch")
    has_splits && (action!="run" || bisect_log<1) &&
        error("Logarithmic subdivision requires a fresh run and a positive count")
    refine_log !== nothing && (action!="run" || has_splits || length(refine_log)!=2 ||
                               refine_log[1]<1 || refine_log[2]<2) &&
        error("Logarithmic subdivision requires a fresh run, positive count and at least two parts")
    (exchange || density) && !(action=="branch" || (action=="run" && source in ("eulerian","z19") &&
        mode in ("default","eulerian"))) && error("Storage changes require a new fixed cloud or branch")
    has_rings && (action!="run" || ir_rings<1) && error("IR rings require a fresh run and a positive count")
    (length(args)==12 || 15<=length(args)<=31) || error("Unexpected experiment inputs")
    balanced && action!="run" && error("Isotope transport changes require a fresh run")
    local_start = length(args)>=31 && parse(Bool,args[31])
    h2_spectrum = length(args)>=30 && !isempty(args[30]) ? Symbol(args[30]) : nothing
    isnothing(h2_spectrum) || (action=="run" && !isempty(args[13])) ||
        error("H₂ spectrum selection requires a fresh cloud and H₂ tables")
    path,threshold,gravity = length(args) >= 15 ? args[13:15] : ("","","false")
    atomic_lines && isempty(path) && error("Compensated atomic lines require coupled H₂ tables")
    diffusion = length(args) >= 16 ? args[16] : ""
    core_cells = length(args) >= 17 ? parse(Int,args[17]) : 1
    spacing = length(args) >= 18 ? Symbol(args[18]) : :log
    no_convection = length(args) >= 19 && parse(Bool,args[19])
    support_msun = length(args)>=20 && !isempty(args[20]) ? parse(Float64,args[20]) : nothing
    cia = length(args)>=21 && parse(Bool,args[21])
    cloud_msun = length(args)>=22 && !isempty(args[22]) ? parse(Float64,args[22]) : nothing
    matched_ir = length(args)>=26 && parse(Bool,args[26])
    precond_lw = length(args)>=27 && parse(Bool,args[27])
    correct_groups = length(args)>=28 && parse(Bool,args[28])
    correct_groups && (isempty(path) || action!="run" || !(source in ("eulerian","z19")) ||
                       !(mode in ("default","eulerian"))) &&
        error("Thermal group correction requires a fresh fixed cloud with H₂ tables")
    precond_lw && !(action=="run" && source in ("eulerian","z19") && mode in ("default","eulerian")) &&
        error("LW preconditioning requires a fresh fixed cloud")
    reconstruct_ir = length(args)>=29 && parse(Bool,args[29])
    transient_ir = matched_ir || reconstruct_ir || ir_rings>1 || (exchange && action=="run") ||
        (length(args)>=24 && parse(Bool,args[24]))
    iteration = length(args)>=25 ? args[25] : ""
    change_lines = !isempty(iteration) || local_start || opaque_core
    if change_lines
        action in ("run","branch") && !isempty(path) ||
            error("Line solver changes require a new run or branch with H₂ tables")
    end
    transient_ir && !(action=="run" && source in ("eulerian","z19")) && error("Transient IR needs a fresh fixed cloud")
    red_density = length(args)>=23 && parse(Bool,args[23])
    red_density && !(action=="run" && source=="eulerian") && error("Red density requires fresh eulerian data")
    cloud_msun === nothing || (action=="run" && source in ("eulerian","z19")) ||
        error("Cloud mass requires fresh eulerian or z19 initial data")
    cia && (action!="run" || isempty(path)) && error("Use CIA with verified H₂ inputs on fresh clouds")
    support_msun === nothing || (action=="run" && source=="z19") ||
        error("Only a fresh z19 cloud can request an initial pressure fit")
    if no_convection
        action == "run" && source == "z19" && isempty(diffusion) ||
            error("Only a fresh z19 control without turbulent diffusion options can omit convection")
    end
    action == "run" || (core_cells == 1 && spacing === :log) || error("Spacing changes require a fresh grid")
    tables = isempty(path) ? nothing : H2Inputs.load(path)
    tol = parse(Float64,rtol)
    prob = if action == "resume"
        restore(dir;exact_runtime=true)
    elseif action == "replay"
        reference(source,tol)
    elseif action == "branch"
        branch(source,tol)
    else
        Titan.ABN02.production(Symbol(source);nz=parse(Int,nz),core_cells,bisect_log,refine_log,spacing,cloud_msun,red_density,transient_ir,matched_ir,reconstruct_ir,ir_rings,support_msun,include_convection=!no_convection,
            h2_tables=tables,h2_spectrum,rtol=tol>0 ? tol : nothing,
            mode=mode=="default" ? nothing : Symbol(mode),inner_rsun=parse(Float64,inner))
    end
    lines = tables === nothing ? nothing : H2Coupling(tables,prob.st.nz)
    fresh_only = !isempty(threshold) || parse(Bool,gravity) || !isempty(diffusion) ||
                 cia || precond_lw || correct_groups || balanced
    fresh_only && action != "run" && error("These physics and tolerance changes require a new cloud")
    if fresh_only || change_lines || has_chemistry
        action=="branch" && change_lines && isempty(prob.cfg.microphysics.h2_tables_sha256) &&
            error("Cannot introduce coupled H₂ transfer on a branch")
        d = Titan.Config.config_to_dict(prob.cfg)
        precond_lw && (d["solver"]["precond_lw"] = true)
        has_chemistry && (d["solver"]["chemistry_rtol_factor"] = chemistry_factor)
        opaque_core && (d["solver"]["h2_opaque_core"] = true)
        local_start && (d["solver"]["h2_local_start"] = true)
        correct_groups && (d["solver"]["correct_thermal_groups"] = true)
        cia && (d["microphysics"]["cia_tables_sha256"] = CIAInputs.digest())
        isempty(threshold) || (d["solver"]["h2_coupling_tol"] = parse(Float64,threshold))
        isempty(iteration) || (d["solver"]["h2_iteration"] = iteration)
        isempty(diffusion) || (d["convection"]["alpha_t"] = parse(Float64,diffusion))
        parse(Bool,gravity) && (d["hydro"]["compatible_gravity_work"] = true)
        if balanced
            d["hydro"]["balanced_isotope_flux"] = true
            d["solver"]["isotope_projection"] = "underflow"
        end
        prob = (;prob...,cfg=Titan.Config.config_from_dict(d))
    end
    if exchange || density
        prob = widen_storage(prob,exchange,density;atomic_lines)
    end
    CIAInputs.prepare(path,prob.cfg,tables)
    if action == "run" && lines !== nothing
        initialize_h2!(prob.st,prob.cfg,prob.bc,lines)
    end
    if action != "resume"
        initialize(dir,prob)
    end
    run(dir,prob,parse(Int,steps),parse(Float64,wall),parse(Int,every),parse(Int,snap),parse(Float64,until);lines)
end
end
if abspath(PROGRAM_FILE) == @__FILE__
    Experiment.main(ARGS)
end
