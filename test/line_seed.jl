# Compare starting fields in a single attempted TR-BDF2 step.
# All hooks live in this process, with no changes to the managed run.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
include("../scripts/line_history.jl")
using LinearAlgebra: BLAS
const TR = Titan.Trbdf2
const start_field = Ref{H2MaterialField}()
const midpoint = Ref{H2MaterialField}()
const seed_mode = Ref(:native)
const memory = Ref(1)
const records = NamedTuple[]
const starts = NamedTuple[]

function start_stage(lines,sink,cfg,bc,theta,dt)
    @assert cfg.mesh.mode===:eulerian && cfg.solver.h2_iteration===:secant
    @assert cfg.solver.integrator===:trbdf2 && cfg.solver.newton_max_iter>=2
    before = lines.transfers
    seed = seed_mode[]
    if theta==0.5
        field = TR._transfer!(lines,sink,cfg,bc)
        start_field[] = field
        used = false
    else
        @assert theta==1 && !isempty(records) && last(records).theta==0.5 && last(records).accepted
        @assert lines.last.field === midpoint[]
        # The first endpoint iterate is the TR state at gamma. The
        # preceding transfer samples the gas halfway through TR.
        use_mid = seed===:mid
        f = use_mid ? midpoint[] : TR._transfer!(lines,sink,cfg,bc)
        fraction = use_mid ? TR.GAMMA/2 : TR.GAMMA
        field = seed===:native ? f : TR._line_prediction(f,start_field[],(1-fraction)/fraction)
        used = field !== f
        if use_mid && !used
            field = TR._transfer!(lines,sink,cfg,bc)
        end
    end
    push!(starts,(;theta,dt,seed,used,transfers=lines.transfers-before))
    field,used
end

function response!(prior,field,defect,b,theta,predicted,small,remaining,dt)
    next,method=history_field!(prior,memory[],field,defect,small,remaining)
    accepted=small && !predicted
    accepted && theta==0.5 && (midpoint[]=field)
    push!(records,(;theta,dt,b.solves,b.newton,b.gmres,b.thermal,b.relative,b.thermal_zone,
                   predicted,small,accepted,method,b.held,b.escaped,b.first_thermal))
    next
end

function install_seed()
    file=joinpath(pkgdir(Titan),"src","solver","H2Coupling.jl")
    @assert Experiment.digest(file)=="64a256650ab862d44f89e9093b6725818b023ef0874580ee4bb2d7c995441e06"
    src=read(file,String)
    body=src[first(findfirst("function _solve_stage!(lines::H2Coupling",src)):first(findfirst("_with_budget(::Nothing",src))-1]
    for (key,value) in (
        "field = _transfer!(lines,sink,cfg,bc)\n    niters" =>
          "field,seeded = Main.start_stage(lines,sink,cfg,bc,θ,dt)\n    niters",
        "previous = nothing" => "previous = nothing; past = Tuple{Main.H2MaterialField,Vector{Float64}}[]",
        "predicted = false\n    gm_start" => "predicted = seeded\n    gm_start",
        "if small && !predicted" => """next_field = Main.response!(past,field,defect,balance,θ,predicted,small,cfg.solver.newton_max_iter-iteration,dt)
        if small && !predicted""",
        "weight = _line_secant_weight(defect,previous.defect)" => "",
        "field = _line_prediction(fresh,previous.field,weight)" => "field = next_field")
        @assert count(key,body)==1
        body=replace(body,key=>value)
    end
    Base.include_string(TR,body,file)
end

function line_tolerance(base,factor)
    divisor=parse(Int,factor)
    @assert divisor>=1
    options=Titan.Config.config_to_dict(base)
    options["solver"]["h2_coupling_tol"]/=divisor
    cfg=Titan.Config.config_from_dict(options)
    @assert (divisor==1)==(cfg==base)
    cfg
end

function experiment(lit,root,out,number,arms...)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    i=parse(Int,number)
    base=Titan.load_config(joinpath(root,"config.toml"))
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    initial=archived_cloud_state(root,base,i-1)
    stop=archived_cloud_state(root,base,i)
    @assert _clock(stop)==Titan.State.clock_after(_clock(initial)...,stop.dt)
    mkdir(out)
    for arm in arms
        seed,depth,factor=split(arm,"-")
        @assert seed in ("native","mid","tr")
        seed_mode[]=Symbol(seed)
        memory[]=parse(Int,depth)
        @assert memory[]>0
        cfg=line_tolerance(base,factor)
        empty!(records)
        empty!(starts)
        state=copy(initial)
        dir=mkdir(joinpath(out,arm))
        advance_window(lit,root,dir,state,cfg,bc,[_clock(stop)],j->false;balanced=true,through=i)
        for (name,rows) in (("initial",starts),("iterations",records)), row in rows
            Experiment.append_row(joinpath(dir,name*".csv"),row)
        end
        @assert _clock(state)==_clock(stop) && length(starts)==2
        @assert count(r->r.accepted,records)==2
        @assert isequal(archived_trial(dir,cfg,i),state)
        if arm=="native-1-1"
            @assert isequal(state,stop)
        end
        println("verified ",arm)
        flush(stdout)
    end
end

function archived_trial(dir,cfg,i)
    s,c=Titan.load_checkpoint(joinpath(dir,"trial-$i.h5"))
    @assert c==cfg && s.step==i
    s
end

if abspath(PROGRAM_FILE)==@__FILE__
    @assert Base.isprecompiled(Base.PkgId(Titan))
    install_seed()
    Base.invokelatest(experiment,ARGS...)
end
