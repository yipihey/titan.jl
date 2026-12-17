# Offline Run 92 experiment. Never change the live solver or a saved state.
using Titan, LinearAlgebra
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))

const hold_after_error = Ref(false)
const predict_curvature = Ref(false)
const attempts = NamedTuple[]
const calls = NamedTuple[]
const individual = Ref(false)
const peak = Ref(0)

function trace_calls(solver;measure=false)
    file=joinpath(solver,"H2Coupling.jl")
    @assert Experiment.digest(file)=="f080bfca4137029618db4932ac0448f2a424352206373e6a31bd80db398f60ce"
    src=read(file,String)
    body=src[first(findfirst("function _solve_stage!(lines::H2Coupling",src)):first(findfirst("_with_budget(::Nothing",src))-1]
    key="niters += result.niters"
    @assert count(key,body)==1
    hook="""
        Main.peak[]=max(Main.peak[],result.niters)
        push!(Main.calls,(;step=st.step+1,dt,stage=θ==1 ? :endpoint : :midpoint,
            iteration,predicted,result.niters,result.ncauchy,result.converged,
            gmres_stage=nk.gmres_total-gm_start))
    """
    if measure
        gate = "_held_gas_closed(sink[:residual]"
        @assert count(gate,body)==1
        body=replace(body,gate=>"Main.thermal_rows(sink,L,dt,cfg.solver.newton_tol)\n        "*gate)
    end
    Base.include_string(Titan.Trbdf2,replace(body,key=>hook*key),file)
end

function instrument_error(solver)
    file = joinpath(solver,"ErrorControl.jl")
    @assert Experiment.digest(file)=="bedefb4152c51647b76c2739b2e91a11be1f28a67743d8b10f8d54f33be0742b"
    # Record the actual normalized terms, including rejected attempts.
    body=replace(read(file,String),"emax = 0.0"=>"emax = 0.0\n    peaks = zeros(8)\n    locations = zeros(Int,8)")
    for (i,(v,k)) in enumerate(zip(("rho","T","E","x","y","u","w"),
                                    ("k","k","k","k","k","j","j")))
        key=v in ("rho","T") ? "emax = max(emax, e_rho, e_T)" : "emax = max(emax, e_$v)"
        @assert count(key,body)==1
        note="if e_$v > peaks[$i]; peaks[$i]=e_$v; locations[$i]=$k; end\n"
        v=="E" && (note*="if g==3 && e_E > peaks[8]; peaks[8]=e_E; locations[8]=k; end\n")
        body=replace(body,key=>note*key)
    end
    body=replace(body,"return emax"=>"""
        @assert maximum(peaks)==emax
        win=argmax(peaks)
        push!(Main.attempts,(;step=st_n.step+1,dt,emax,limiter=(:rho,:T,:E,:x,:y,:u,:w)[win],
            zone=locations[win],rho=peaks[1],temperature=peaks[2],radiation=peaks[3],
            chemistry=peaks[4],nuclear=peaks[5],velocity=peaks[6],convection=peaks[7],lw=peaks[8]))
        return emax
    """)
    Base.include_string(Titan.Trbdf2,body,file)
end

function instrument(study)
    solver = joinpath(pkgdir(Titan),"src","solver")
    instrument_error(solver)
    file=joinpath(solver,"Trbdf2.jl")
    @assert Experiment.digest(file)=="7782985b424509e18fb6bdcc173a4928458abb74e37beb85528c386fb496537d"
    src=read(file,String)
    body=src[first(findfirst("function advance_step!(",src)):first(findfirst("export GAMMA",src))-1]
    if study
        trace_calls(solver)
        # Reset on each attempted TR stage. Include both endpoint solves
        # when the solver retries without cross-stage Jacobian reuse.
        start="res1 = _solve_stage!(lines, st_g,"
        effort="max_st_it  = max(res1.niters, st2_it)"
        @assert count(start,body)==count(effort,body)==1
        body=replace(body,start=>"Main.peak[]=0\n"*start,
            effort=>effort*"\nif Main.individual[]; max_st_it=Main.peak[]; end")
    end
    key="fac = if err > 0.0"
    @assert count(key,body)==1
    hook="""
    if Main.hold_after_error[] && nrej_err>0
        fac_max=min(1.0,fac_max)
    end
    # If err ≈ A h², extrapolate A geometrically by one step. Only
    # restrict a proposal, retaining the native safety and shrink limit.
    if Main.predict_curvature[] && min(st.ctrl.dt_prev,st.ctrl.err_prev,err)>0
        ratio=(dt/st.ctrl.dt_prev)*sqrt(st.ctrl.err_prev/err)
        fac_max=min(fac_max,max(0.5,0.9*ratio/sqrt(err)))
    end
    """
    Base.include_string(Titan.Trbdf2,replace(body,key=>hook*key),file)
end

function replay(study,root,lit,out,arms...)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    start=joinpath(root,"ck",study ? "ck_000000116.h5" : "ck_000000077.h5")
    @assert Experiment.digest(start)==(study ?
        "88153ad32baf21e4ac55ee4e4453e57f6a7e1aa78aeccd1fada1e02dbf949fa4" :
        "7f5e2e21ab743e1cb34aebf010ebac5f3a288393cf383a60368c1a250b013ad8")
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    tables=Experiment.H2Inputs.load(lit)
    mkdir(out)
    target=study ? 1.373186e14 : 1.35e14
    for arm in arms
        @assert arm in (study ? ("warm","control","individual","ref8","ref16") :
                                ("warm","control","hold","predict","ref16","ref32"))
        st,cfg=Experiment.load_checkpoint(start)
        @assert cfg==Titan.load_config(joinpath(root,"config.toml")) && cfg.solver.precond_lw
        Experiment.CIAInputs.prepare(lit,cfg,tables)
        hold_after_error[]=arm=="hold"
        predict_curvature[]=arm=="predict"
        individual[]=arm=="individual"
        empty!(calls)
        empty!(attempts)
        cap=startswith(arm,"ref") ? (target-st.time-st.time_lo)/parse(Int,arm[4:end]) : Inf
        prob=(;st,cfg,bc)
        dir=mkdir(joinpath(out,arm))
        mkdir(joinpath(dir,"ck"))
        Experiment.initialize(dir,prob)
        lines=Experiment.H2Coupling(tables,st.nz)
        Experiment.run(dir,prob,arm=="warm" ? 1 : 64,5400.,1,1,target;lines,dt_cap=cap)
        for row in attempts
            Experiment.append_row(joinpath(dir,"attempts.csv"),row)
        end
        for row in calls
            Experiment.append_row(joinpath(dir,"calls.csv"),row)
        end
        @assert arm=="warm" ? st.step==(study ? 117 : 78) : (st.time,st.time_lo)==(target,0.)
        println("Completed ",arm," at ",st.step)
        flush(stdout)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    study=first(ARGS)=="--stages"
    instrument(study)
    Base.invokelatest(replay,study,(study ? ARGS[2:end] : ARGS)...)
end
