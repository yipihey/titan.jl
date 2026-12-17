# Isolate errors due to the H₂ starting field from time discretization.
include("line_seed.jl")

function seed_window(lit,root,out,number,mode,factor="1",last_number=number)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    @assert mode in ("mid","native")
    seed_mode[]=Symbol(mode)
    i=parse(Int,number)
    base=Titan.load_config(joinpath(root,"config.toml"))
    cfg=line_tolerance(base,factor)
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    initial=archived_cloud_state(root,base,i-1)
    stop=archived_cloud_state(root,base,i)
    mkdir(out)
    if cfg!=base
        save_checkpoint(joinpath(out,"initial.h5"),initial,cfg)
        restored,options=Titan.load_checkpoint(joinpath(out,"initial.h5"))
        @assert isequal(restored,initial) && options==cfg
    end
    function run(name,state,targets)
        expected=state.step+length(targets)
        dir=mkdir(joinpath(out,name))
        function observe(s,nk)
            @assert length(starts)==count(r->r.accepted,records)==2
            for (key,rows) in (("initial",starts),("iterations",records))
                for row in rows
                    Experiment.append_row(joinpath(dir,key*".csv"),(;step=s.step,row...))
                end
                empty!(rows)
            end
        end
        advance_window(lit,root,dir,state,cfg,bc,targets,j->false;balanced=true,observe)
        @assert _clock(state)==last(targets) && state.step==expected
        @assert isequal(archived_trial(dir,cfg,state.step),state)
        state
    end
    finish=parse(Int,last_number)
    @assert finish>=i
    if finish>i
        # Warm up with one previously measured interval. Bisect the
        # remaining recorded intervals to keep both paths on common clocks
        # without overriding either controller's maximum allowed step.
        goals=[_clock(stop)]
        for k in i+1:finish
            next=archived_cloud_state(root,base,k)
            @assert Titan.State.clock_after(last(goals)...,next.dt)==_clock(next)
            push!(goals,Titan.State.clock_after(last(goals)...,next.dt/2),_clock(next))
        end
        state=run("series",copy(initial),goals)
        resumed=archived_trial(joinpath(out,"series"),cfg,state.step-1)
        @assert isequal(run("restart",resumed,goals[end:end]),state)
        println("verified ",mode," through ",finish)
        return
    end
    for parts in (1,2,4)
        goals=[Titan.State.clock_after(_clock(initial)...,stop.dt*(j/parts)) for j=1:parts]
        @assert last(goals)==_clock(stop)
        state=run(string(parts),copy(initial),goals)
        if parts==1 && mode=="native" && cfg==base
            @assert isequal(state,stop)
        elseif parts==2
            resumed=archived_trial(joinpath(out,"2"),cfg,i)
            @assert isequal(run("restart",resumed,goals[2:end]),state)
        end
        println("verified ",mode," ",parts)
        flush(stdout)
    end
end

@assert Base.isprecompiled(Base.PkgId(Titan))
install_seed()
Base.invokelatest(seed_window,ARGS...)
