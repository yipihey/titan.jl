# Run with -L before cloud_lw_native.jl in a fresh process. A reference
# step table supplies only the target clock (and the refinement mesh).
length(ARGS)==13 || error("Expected line-depth inputs followed by POLICY REFERENCE_STEPS")
const reference_path=pop!(ARGS)
const work_policy=Symbol(pop!(ARGS))
work_policy in (:sum,:peak,:half) || error("Unknown work policy")
include("lw_line_depth.jl")
const peak_gas=Ref(0)
const policy_trace=Ref{NamedTuple}()

# At iteration 1 of each midpoint we also begin a new attempt. Never
# carry work from a rejected attempt into the successful stage count.
function depth_update(st::Titan.SimState,sink,L,cfg,dt,theta,x,result,previous,older,predicted,field,r)
    theta==0.5 && x.solves==1 && (peak_gas[]=0)
    peak_gas[]=max(peak_gas[],result.niters)
    invoke(depth_update,NTuple{13,Any},st,sink,L,cfg,dt,theta,x,result,previous,older,predicted,field,r)
end

function stage_work(total,lines)
    gas=peak_gas[]
    refresh=max(lines.midpoint.solves,lines.endpoint.solves)
    @assert 1<=gas<=total && refresh>=1
    # Both nested loops have the same configured iteration budget.
    # The larger count measures proximity to either limit.
    used=work_policy==:peak ? max(gas,refresh) : total
    policy_trace[]=(;total,gas,refresh,used)
    used
end

function install_work(root)
    file,body=source_function(root,"solver/Trbdf2.jl","advance_step!";
        supported=("7782985b424509e18fb6bdcc173a4928458abb74e37beb85528c386fb496537d",))
    effort="max_st_it  = max(res1.niters, st2_it)"
    test="if err <= TRBDF2_ACCEPT_LIMIT"
    proposal="compression = _lagrangian_dt_phys(st, cfg, bc)"
    @assert all(x->count(x,body)==1,(effort,test,proposal))
    Base.include_string(Titan.Trbdf2,replace(body,
        effort=>"max_st_it = Main.stage_work(max(res1.niters,st2_it),lines)",
        test=>"Main.work_attempt(st_n.step+1,dt,err,TRBDF2_ACCEPT_LIMIT)\n                            "*test,
        proposal=>"Main.note_factor(fac_max,fac,has_cauchy)\n                                "*proposal),file)
end

function work_attempt(step,dt,err,limit)
    Experiment.append_row(joinpath(folder,"attempts.csv"),(;step,dt,err,limit))
end
note_factor(ceiling,factor,cauchy)=(policy_trace[]=(;policy_trace[]...,ceiling,factor,cauchy))

function compare_schedule(st,contract)
    first=st.step+1
    rows=split.(readlines(reference_path)[2:end],',')
    data=filter(r->first<=parse(Int,r[1])<=lw_stop,rows)
    @assert parse.(Int,getindex.(data,1))==collect(first:lw_stop)
    times=Tuple{Float64,Float64}[]
    t=_clock(st)
    for r in data
        dt=parse(Float64,r[4])
        # Reproduce the anchor without subdivision in all three runs.
        bins=work_policy==:half && parse(Int,r[1])>first ? 2 : 1
        for _ in 1:bins
            t=Titan.State.clock_after(t...,dt/bins)
            push!(times,t)
        end
        @assert t==Tuple(parse.(Float64,r[2:3]))
    end
    contract["methods"][basename(@__FILE__)]=Experiment.digest(@__FILE__)
    contract["methods"]["cloud_refinement.jl"]=Experiment.digest(joinpath(@__DIR__,"cloud_refinement.jl"))
    contract["trial"]["work"]=Dict("policy"=>String(work_policy),"source"=>lw_input_sha,
        "reference"=>Experiment.digest(reference_path),"target"=>lw_stop)
    work_policy==:half ? times : [last(times)]
end

function observe_work(dir,st,before,cap,nk)
    row=policy_trace[]
    Experiment.append_row(joinpath(dir,"controller.csv"),
        (;step=st.step,prior=before.dt_next,cap,row...,next=st.dt_next,limiter=nk.next_limiter))
end

function run_cloud(lit::String,root,pin,schedule,dir::String,capacity,ray_rows,first_step,resume_path)
    @assert basename(PROGRAM_FILE)=="cloud_lw_native.jl" && dir==folder
    @assert first_step>=length(readlines(schedule)) && first_step<=lw_stop
    @assert basename(resume_path)=="checkpoint-$(first_step-1)"
    install_work(root)
    file=joinpath(@__DIR__,"cloud_ir_coupled.jl")
    @assert Experiment.digest(file)=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde"
    src=read(file,String)
    mark="function run_cloud("
    body=src[first(findfirst(mark,src)):first(findfirst("function use_ray_rows!",src))-1]
    restore="st,s,history=read_stream(resume,cfg,initial,contract)"
    loop="for step in st.step+1:last_step"
    record="record!(dir,st,stage,before,L,r,s,measured,nk.gmres_total-gm,cfg,bc)"
    @assert all(x->count(x,body)==1,(mark,restore,loop,record,"cap=Inf"))
    Base.include_string(Main,replace(body,
        mark=>"function work_window(",
        restore=>"st,s,history=read_reference(resume,cfg,initial,contract)\n        targets=compare_schedule(st,contract)",
        loop=>"for goal in targets\n        while _clock(st)<goal\n        step=st.step+1",
        "cap=Inf"=>"cap=refinement_cap(_clock(st),goal,st.dt_next,cfg.solver.dt_min,true)",
        record=>record*"\n        @assert _clock(before)<_clock(st)<=goal\n        observe_work(dir,st,before,cap,nk)",
        "    verify_cloud_inputs(root,pin,0,23)\nend"=>"        end\n    @assert _clock(st)==last(targets)\n    verify_cloud_inputs(root,pin,0,23)\nend"),file)
    Base.invokelatest(work_window,lit,root,pin,schedule,dir,capacity,ray_rows,lw_stop,resume_path)
end
