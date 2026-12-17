# Isolate errors due to the H₂ starting field from time discretization.
include("line_seed.jl")

function seed_window(lit,root,out,number,mode,factor="1")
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
    for parts in (1,2,4)
        goals=[Titan.State.clock_after(_clock(initial)...,stop.dt*(j/parts)) for j=1:parts]
        @assert last(goals)==_clock(stop)
        function run(name,state,targets)
            dir=mkdir(joinpath(out,name))
            function observe(s,nk)
                @assert length(starts)==count(r->r.accepted,records)==2
                for (name,rows) in (("initial",starts),("iterations",records))
                    for row in rows
                        Experiment.append_row(joinpath(dir,name*".csv"),(;step=s.step,row...))
                    end
                    empty!(rows)
                end
            end
            advance_window(lit,root,dir,state,cfg,bc,targets,j->false;balanced=true,observe)
            @assert _clock(state)==_clock(stop) && state.step==i+parts-1
            @assert isequal(archived_trial(dir,cfg,state.step),state)
            state
        end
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
