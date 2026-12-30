module ExperimentIntegration
using Titan, Test, TOML
include(joinpath(@__DIR__,"..","scripts","experiment.jl"))
using .Experiment

@testset "H₂ refresh diagnostics preserve resumed stage columns" begin
    mktempdir() do dir
        path = joinpath(dir,"h2_stages.csv")
        b = (;solves=2,held=1.,escaped=1.,relative=0.,thermal=0.,newton=8,gmres=30,
             predictions=0,first_thermal=1e-7,thermal_zone=1,first_relative=0.02,first_thermal_zone=9)
        Experiment.append_h2_stage(Experiment.stage_history(path),1,:midpoint,b)
        Experiment.append_h2_stage(Experiment.stage_history(path),1,:endpoint,b)
        header,mid,lastrow = readlines(path)
        @test endswith(header,",first_relative,first_thermal_zone")
        @test endswith(mid,",0.02,9") && endswith(lastrow,",0.02,9")
        write(path,first(split(header,",first_relative"))*"\n")
        Experiment.append_h2_stage(Experiment.stage_history(path),2,:midpoint,b)
        @test all(row->length(split(row,','))==12,readlines(path))
    end
end

@testset "Record the active Titan load mode on exact resumes" begin
    runtime = Experiment.runtime_signature()
    mode = runtime["titan_load_mode"]
    @test mode in ("source","package_image","module_cache","sysimage")
    record = Dict("runtime"=>runtime)
    @test isnothing(Experiment.check_runtime(record))
    runtime["titan_load_mode"] = mode == "source" ? "package_image" : "source"
    @test_throws "titan_load_mode" Experiment.check_runtime(record)
end

@testset "Widen storage only on explicit, independent experiments" begin
    base = Titan.ABN02.production(:eulerian;nz=12)
    @test_throws ArgumentError Experiment.widen_storage(base,true,false)
    cloud = Titan.ABN02.production(:eulerian;nz=12,transient_ir=true)
    cloud.st.ir_lo[1] = eps(cloud.st.E[1,1])/4
    original = copy(cloud.st)
    for (exchange,density) in ((true,false),(false,true),(true,true))
        wider = Experiment.widen_storage(cloud,exchange,density)
        @test isequal(cloud.st,original)
        @test wider.st.ir_lo==cloud.st.ir_lo
        @test size(wider.st.E_lo)==(exchange ? cloud.st.ngroups : 1,12)
        @test all(iszero,wider.st.E_lo[2:end,:])
        @test wider.st.rho_lo==zeros(density ? 12 : 0)
        for f in fieldnames(typeof(original))
            f in (:E_lo,:rho_lo) && continue
            @test isequal(getfield(wider.st,f),getfield(original,f))
        end
        if density
            wider.st.rho_lo[2] = eps(wider.st.rho[2])/4
        end
        if exchange
            wider.st.E_lo[2,1] = eps(wider.st.E[2,1])/4
        end
        again = Experiment.widen_storage(wider,true,true)
        @test again.st.E_lo[1:size(wider.st.E_lo,1),:]==wider.st.E_lo
        @test again.st.rho_lo[1:length(wider.st.rho_lo)]==wider.st.rho_lo
        mktempdir() do dir
            file = joinpath(dir,"state.h5")
            Titan.save_checkpoint(file,again.st,again.cfg)
            @test isequal(Titan.load_checkpoint(file),(again.st,again.cfg))
        end
    end
    for action in ("resume","replay")
        args = [action,"unused","-","12","-1","default","0.03","0","1e6","1","1","1e15"]
        @test_throws ErrorException Experiment.main([args;"--compensated-exchange"])
        @test_throws ErrorException Experiment.main([args;"--compensated-density"])
        @test_throws ErrorException Experiment.main([args;"--compensated-atomic-lines"])
        @test_throws "Logarithmic subdivision requires a fresh run" Experiment.main([args;"--bisect-log=3"])
        @test_throws "Logarithmic subdivision requires a fresh run" Experiment.main([args;"--refine-log=2,4"])
    end
    args = ["run","unused","z19","12","-1","default","0.03","0","1e6","1","1","1e15"]
    # All four options must reach their own checks regardless of order.
    opts = ["--bisect-log=3","--ir-rings=2","--compensated-atomic-lines","--compensated-density"]
    for order in (opts,reverse(opts))
        @test_throws "Compensated atomic lines require coupled H₂ tables" Experiment.main([args;order])
    end
end

@testset "Exact managed continuation ($spacing, balanced=$balanced, split=$split_log)" for (spacing,balanced,split_log) in (("log",false,0),("sinh",false,0),("log",true,0),("log",false,3))
    mktempdir() do tmp
        function start(name,n)
            dir = joinpath(tmp,name)
            mkpath(dir)
            args = ["run",dir,"eulerian","12","0.02","default","0.03",string(n),"1e6","1","1","1e15"]
            spacing == "sinh" && append!(args,["","","false","","1",spacing])
            balanced && push!(args,"--balanced-isotopes")
            split_log>0 && push!(args,"--bisect-log=$split_log")
            Experiment.main(args)
            dir
        end
        cont = start("continuous",2)
        split_dir = start("split",1)
        meta = TOML.parsefile(joinpath(split_dir,"latest.toml"))
        @test meta["runtime"] == Experiment.runtime_signature()
        @test meta["runtime"]["opt_level"] == Base.JLOptions().opt_level
        @test isnothing(Experiment.check_runtime(meta))
        meta["runtime"]["opt_level"] = (meta["runtime"]["opt_level"] + 1) % 4
        @test_throws ErrorException Experiment.check_runtime(meta)
        @test_throws ErrorException Experiment.check_runtime(Dict())
        # Fixed Eulerian faces must survive both stages and a fresh workspace.
        grid = Titan.ABN02.production(:eulerian;nz=12,spacing=Symbol(spacing),bisect_log=split_log).st.r
        @test iszero(first(grid))
        @test isequal(Experiment.restore(split_dir).st.r,grid)
        @test isequal(Experiment.restore(cont).st.r,grid)
        before=read(joinpath(split_dir,"ck","ck_000000001.h5"))
        ledger = joinpath(split_dir,"solver.csv")
        counters = ["step_allocated_bytes","step_gc_s","process_peak_rss_bytes"]
        @test split(readline(ledger),',')[end-2:end]==counters
        if balanced # also exercise the old schema during a real restart
            write(ledger,join((join(split(r,',')[1:end-3],',') for r in readlines(ledger)),"\n")*"\n")
        end
        open(joinpath(split_dir,"solver.csv"),"a") do io
            println(io,"9999,stale")
        end
        checks = joinpath(split_dir,"radiation_midpoints.csv")
        write(checks,"step,check\n1,1\n1,2\n2,1\n")
        errors = joinpath(split_dir,"step_errors.csv")
        @test isfile(errors)
        @test endswith(readline(errors),",material_family,material_k,material_component,material_value")
        expected = readlines(joinpath(cont,"step_errors.csv"))
        if balanced
            # Simulate a history written before the material columns existed.
            legacy(rows) = [join(split(row,',')[1:end-4],',') for row in rows]
            write(errors,join(legacy(readlines(errors)),"\n")*"\n")
            expected = legacy(expected)
        end
        open(errors,"a") do io
            println(io,"2,1,stale")
        end
        Experiment.main(["resume",split_dir,"-","100","-1","default","0.03","1","1e6","1","1","1e15"])
        @test readlines(errors)==expected
        @test readlines(checks) == ["step,check","1,1","1,2"]
        first_row = split(readlines(joinpath(split_dir,"conservation.csv"))[2],',')
        @test abs(parse(Float64, last(first_row))) < 1e-11
        @test before == read(joinpath(split_dir,"ck","ck_000000001.h5"))
        restored = Experiment.restore(split_dir).cfg
        @test restored.hydro.balanced_isotope_flux == balanced
        @test restored.solver.isotope_projection == (balanced ? :underflow : :extended)
        @test isequal(Experiment.restore(cont).st,Experiment.restore(split_dir).st)
        @test length(readlines(joinpath(split_dir,"solver.csv")))==3
        @test read(joinpath(cont,"diagnostics.csv"))==read(joinpath(split_dir,"diagnostics.csv"))
        @test read(joinpath(cont,"conservation.csv"))==read(joinpath(split_dir,"conservation.csv"))
        @test read(joinpath(cont,"export","frames.f32"))==read(joinpath(split_dir,"export","frames.f32"))
        @test TOML.parsefile(joinpath(split_dir,"status.toml"))["step"]==2
        status = TOML.parsefile(joinpath(split_dir,"status.toml"))
        @test status["h2_cooling"] == "analytic" && !status["h2_ali_coupled"]
        @test status["step_allocated_bytes"] > 0 && status["process_peak_rss_bytes"] > 0
        header,first_step,last_step = split.(readlines(ledger),',')
        @test length(header)==length(first_step)==length(last_step)
        if balanced
            @test last(header)=="time_lo_s"
        else
            @test last_step[end-2:end]==[string(status[k]) for k in counters]
        end
    end
end
end

module ControllerChecks
using Test, Titan
using Titan.Driver: run!
using Titan.Residuals: EqLayout
using Titan.Trbdf2: advance_step!, TRBDF2_ACCEPT_LIMIT
using Titan.NewtonKrylov: NKWorkspace
@testset "Locate timestep curvature at the original stage and component" begin
    st,cfg,_ = Titan.ABN02.production(:eulerian;nz=12)
    locate(mid) = Titan.Trbdf2.error_peak(st,mid,st,cfg)
    data = Titan.Config.config_to_dict(cfg)
    @test !haskey(data["solver"],"chemistry_rtol_factor")
    @test Titan.Config.config_from_dict(data).solver.chemistry_rtol_factor == 1
    for invalid in (0.,-1.,Inf,NaN)
        data["solver"]["chemistry_rtol_factor"] = invalid
        @test_throws ErrorException Titan.Config.config_from_dict(data)
    end
    data["solver"]["chemistry_rtol_factor"] = 4.
    trial = Titan.Config.config_from_toml(Titan.Config.config_to_toml(Titan.Config.config_from_dict(data)))
    @test trial.solver.chemistry_rtol_factor == 4
    uniform = locate(st)
    @test (uniform.family,uniform.k,uniform.value)==(:rho,1,0.)
    for (family,field,i,change) in ((:rho,:rho,0,st.rho[3]),(:T,:T,0,st.T[3]),
                 (:u,:u,0,1.),(:w,:w,0,1.),(:x,:x_chem,2,0.01),
                 (:y,:Y_nuc,3,0.01),(:E,:E,2,sum(st.E[:,3])))
        mid = copy(st)
        array = getfield(mid,field)
        index = iszero(i) ? (3,) : (i,3)
        array[index...] += change
        peak = locate(mid)
        @test (peak.family,peak.k,peak.component)==(family,3,i)
        @test peak.before==peak.after==getfield(st,field)[index...]
        @test peak.mid==array[index...]
        @test peak.value==Titan.Trbdf2.estimate_error(st,mid,st,cfg)>0
        adjusted = Titan.Trbdf2.error_peak(st,mid,st,trial)
        if family === :x
            @test adjusted == merge(peak,(value=peak.value/4,weight=peak.weight/4))
            mid.T[3] *= sqrt(array[index...]+peak.scale)/sqrt(peak.before+peak.scale)
            @test locate(mid).family === :x
            @test Titan.Trbdf2.error_peak(st,mid,st,trial).family === :T
        else
            @test adjusted == peak
        end
    end
    mixed = copy(st)
    mixed.x_chem[2,5] += 1e-5
    chemistry = locate(mixed)
    mixed.E[2,3] += sum(st.E[:,3])
    overall,material = Titan.Trbdf2._error_peaks(st,mixed,st,cfg)
    @test overall == locate(mixed) && overall.family === :E
    @test material == chemistry && material.family === :x && material.k == 5
    broken = copy(st)
    broken.T[3] = NaN
    @test isnan(locate(broken).value)
end

@testset "Time and error bounds hold for direct callers" begin
    st,cfg,bc = Titan.ABN02.production(:eulerian;nz=12)
    L = EqLayout(cfg)
    nk = NKWorkspace(L.neqn, st.nz+1)
    initial = copy(st)
    @test advance_step!(st,nk,cfg,bc,L;dt_cap=cfg.solver.dt_min/2).mode == :infeasible_dt
    @test isequal(st,initial)
    late = copy(st)
    late.time = 1e14
    tiny = advance_step!(late,nk,cfg,bc,L;dt_cap=cfg.solver.dt_min)
    @test tiny.ok && tiny.dt_used == cfg.solver.dt_min
    @test late.time == 1e14 && late.time_lo == tiny.dt_used
    # Exhaust even the second word of the clock.
    late.time = 1e38
    late.time_lo = 1e18
    before = copy(late)
    @test advance_step!(late,nk,cfg,bc,L;dt_cap=cfg.solver.dt_min).mode == :time_resolution
    @test isequal(late,before)

    @testset "Completion requires reaching the requested clock time" begin
        target = 1e14
        opts = Titan.Config.config_to_dict(cfg)
        solver = opts["solver"]
        solver["t_stop"] = target
        solver["max_steps"] = 1
        one_step = Titan.Config.config_from_dict(opts)
        last = copy(initial)
        last.time = target - 1.0
        before_last = copy(last)
        # The old relative stopping tolerance silently skipped this second.
        solver["dt_min"] = 2.0
        @test run!(last,Titan.Config.config_from_dict(opts),bc) == (:infeasible_dt,0)
        @test isequal(last,before_last)
        @test run!(last,one_step,bc) == (:t_stop,1)
        @test last.time == target
        @test run!(last,one_step,bc) == (:t_stop,0)
        last.time_lo = -one_step.solver.dt_min
        @test run!(last,one_step,bc) == (:t_stop,1)
        @test last.time == target && last.time_lo == 0

        # An unbounded target leaves the step budget in control.
        solver["t_stop"] = Inf
        @test run!(last,Titan.Config.config_from_dict(opts),bc) == (:max_steps,1)
        @test last.time > target
    end

    # Force an accurate Newton solve with an impossible curvature target at
    # the floor. The rejected state must survive for a clean restart.
    d = Titan.Config.config_to_dict(cfg)
    d["solver"]["dt_min"] = st.dt_next
    d["solver"]["dterr_rtol"] = eps(Float64)
    strict = Titan.Config.config_from_dict(d)
    error_log = NamedTuple[]
    stage_log = NamedTuple[]
    r = advance_step!(st,nk,strict,bc,L;error_log,stage_log,log_material_peak=true)
    @test [e.stage for e in stage_log] == [:tr, :bdf]
    @test all(e -> e.status == :converged && e.attempt == 1, stage_log)
    @test !r.ok && r.mode == :error_floor
    @test only(error_log).material_value <= only(error_log).value
    @test !only(error_log).accepted && only(error_log).value==r.err_est
    @test isfinite(r.err_est) && r.err_est > TRBDF2_ACCEPT_LIMIT
    initial.ctrl.n_reject_err += 1
    @test isequal(st,initial)
    @test NewtonKrylov._BAND_CHUNK == 25 && length(nk.δd_band) == nk.n

    stage = copy(st)
    plain = copy(st)
    plain_nk = NKWorkspace(L.neqn, st.nz+1)
    traced_nk = NKWorkspace(L.neqn, st.nz+1)
    for _ in 1:2
        empty!(error_log)
        empty!(stage_log)
        gm = traced_nk.gmres_total
        step = advance_step!(st,traced_nk,cfg,bc,L;st_g_out=stage,error_log,stage_log)
        @test isequal(step,advance_step!(plain,plain_nk,cfg,bc,L))
        @test isequal(st,plain)
        @test sum(e.gmres for e in stage_log) == traced_nk.gmres_total - gm
        @test all(e -> e.wall_s >= 0 && e.dt_s > 0, stage_log)
        @test last(stage_log).dt_s == step.dt_used
        @test sum(e.newton for e in stage_log if e.attempt == last(stage_log).attempt) == step.niters
        @test step.ok && step.mode == :trbdf2
        @test count(e->e.accepted,error_log)==1 && last(error_log).accepted
        @test last(error_log).value==step.err_est && last(error_log).dt_s==step.dt_used
        @test isequal(stage.r,initial.r)
        @test isequal(st.r,initial.r)
    end
end
end
