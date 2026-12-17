# Re-evaluate a single Run 93 step on the exact accepted clock.
include("probe_cloud_growth.jl")
include("../scripts/line_history.jl")
include("../scripts/verified_cloud.jl")

const memory = Ref(1)
const trace = NamedTuple[]
function record!(past,field,defect,b,theta,predicted,small,remaining)
    proposal,method=history_field!(past,memory[],field,defect,small,remaining)
    push!(trace,(;theta,b.solves,b.newton,b.gmres,b.thermal,b.relative,b.thermal_zone,
                  predicted,small,method,accepted=small && !predicted))
    proposal
end

function install_history()
    solver=joinpath(pkgdir(Titan),"src","solver")
    instrument_error(solver)
    file=joinpath(solver,"H2Coupling.jl")
    @assert Experiment.digest(file)=="fc20b897e2ae729aeafeac935b02a3aec49eb0beff556c53bc5887d7bebe6891"
    src=read(file,String)
    body=src[first(findfirst("function _solve_stage!(lines::H2Coupling",src)):first(findfirst("_with_budget(::Nothing",src))-1]
    # Reuse the native budget, predictor eligibility and final unpredicted solve.
    for (key,value) in (
        "previous = nothing"=>"previous = nothing; past = Tuple{Main.H2MaterialField,Vector{Float64}}[]",
        "if small && !predicted"=>"""next = Main.record!(past,field,defect,balance,θ,predicted,small,cfg.solver.newton_max_iter-iteration)
        if small && !predicted""",
        "weight = _line_secant_weight(defect,previous.defect)"=>"",
        "field = _line_prediction(fresh,previous.field,weight)"=>"field = next")
        @assert count(key,body)==1
        body=replace(body,key=>value)
    end
    Base.include_string(Titan.Trbdf2,body,file)
end

function line_config(base,arm)
    # A suffix x10 tightens only the two existing H₂ coupling checks.
    depth,refine=parse.(Int,split(arm,"x"))
    @assert depth>0 && refine>=1
    memory[]=depth
    params=Titan.Config.config_to_dict(base)
    params["solver"]["h2_coupling_tol"]=base.solver.h2_coupling_tol/refine
    cfg=Titan.Config.config_from_dict(params)
    @assert refine!=1 || cfg==base
    cfg
end

function line_trial(run,lit,pin,out,k,arms...)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    verify_cloud_inputs(run,pin,k-1,k)
    base=Titan.load_config(joinpath(run,"config.toml"))
    bc=Experiment.read_boundary(joinpath(run,"boundary.toml"))
    tables=Experiment.H2Inputs.load(lit)
    Experiment.CIAInputs.prepare(lit,base,tables)
    expected=archived_cloud_state(run,base,k)
    @assert base.solver.h2_iteration==:secant && base.solver.correct_thermal_groups
    mkdir(out)
    for arm in arms
        cfg=line_config(base,arm)
        empty!(trace)
        empty!(attempts)
        st=archived_cloud_state(run,base,k-1)
        @assert st.dt_next==expected.dt
        prob=(;st,cfg,bc)
        dir=mkdir(joinpath(out,arm))
        mkdir(joinpath(dir,"ck"))
        Experiment.initialize(dir,prob)
        lines=Experiment.H2Coupling(tables,st.nz)
        Experiment.run(dir,prob,1,5400.,1,1,Inf;lines)
        for (log,rows) in (("iterations",trace),("attempts",attempts)), row in rows
            Experiment.append_row(joinpath(dir,log*".csv"),row)
        end
        @assert (st.step,st.time,st.time_lo,st.dt)==(k,expected.time,expected.time_lo,expected.dt)
        @assert isequal(archived_cloud_state(dir,cfg,k-1),archived_cloud_state(run,base,k-1))
        @assert isequal(archived_cloud_state(dir,cfg,k),st)
        @assert count(x->x.accepted,trace)==2 && length(attempts)==1
        println("depth ",arm," completed ",k," with ",length(trace)," coupling balances")
        flush(stdout)
    end
    verify_cloud_inputs(run,pin,k-1,k)
end

if abspath(PROGRAM_FILE)==@__FILE__
    install_history()
    Base.invokelatest(line_trial,ARGS[1:4]...,parse(Int,ARGS[5]),ARGS[6:end]...)
end
