# Coupled IR refinement on the verified Run 98 comparison interval.
# Only the starting angular representation changes. Never resume this slice.
include("ir_front_angles.jl")
include("../scripts/cloud_window_steps.jl")
using Titan.Config: config_from_dict, config_to_dict

function initial_rings(st,cfg,bc,p,profile)
    @assert cfg.radiation.ir_rings==1 && p in LEVELS && profile in (:flat,:shaped)
    p==1 && return copy(st),cfg
    L=Experiment.check_layout(st,cfg)
    # The prescribed-sweep diagnostic orders all parent paths for a
    # subdivision together. The solver stores consecutive impact rings.
    input=shape_history(st,cfg,bc,L)[p,profile]
    spec=config_to_dict(cfg)
    spec["radiation"]["ir_rings"]=p
    settings=config_from_dict(spec)
    grid=Rays.geometry(st.r,p).disk
    src=Rays.disk(st.r)
    trial=copy(st)
    trial.ir_history=similar(input)
    count=length(src.length)
    for j in eachindex(grid.area), k in grid.turn[j]:st.nz
        i=grid.turn[j]
        q=src.offset[i]+k+mod(j-1,p)*count
        trial.ir_history[grid.offset[j]+k,:].=view(input,q,:)
    end
    Experiment.check_layout(trial,settings)
    # A reordered mean must reproduce the parent integral separately
    # for both directions, on the scale of the total intensity.
    T=bc.T_rad_outer
    bath=Titan.Constants.A_RAD*T^4*Titan.MultigroupRad.planck_group_fracs!(
        zeros(L.ng),T,L.ng,cfg.radiation.edges_ev)[1]
    for i in 1:st.nz,k in i:st.nz,col in 1:2
        old=src.offset[i]+k
        target=(bath+st.ir_history[old,col])+st.ir_history[old,col+2]
        total=0.
        for j in (i-1)*p+1:i*p
            id=grid.offset[j]+k
            value=(bath+trial.ir_history[id,col])+trial.ir_history[id,col+2]
            @assert value>=0
            total+=grid.area[j]*grid.length[id]*value
        end
        @assert abs(total/(src.area[i]*src.length[old])-target)<=32p*eps()*target
    end
    trial,settings
end

function coupled(lit,window,out,p,profile,parts)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    root=joinpath(window,"cloud")
    start,cfg=Titan.load_checkpoint(joinpath(window,"precision","initial.h5"))
    @assert start.step==1042 && cfg.radiation.compensated_exchange
    verify_cloud_inputs(root,joinpath(root,"pin","prefix.sha256"),1042:1044)
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    replay_tables(lit,cfg)
    trial,settings=initial_rings(start,cfg,bc,p,profile)
    mkdir(out)
    initial=joinpath(out,"initial.h5")
    save_checkpoint(initial,trial,settings)
    st,c=Titan.load_checkpoint(initial)
    @assert isequal(st,trial) && c==settings
    println("Verified initial state ",p," ",profile)
    flush(stdout)
    for n in parts
        dir=mkdir(joinpath(out,string(n)))
        state=copy(st)
        goals=[Titan.State.clock_after(_clock(st)...,st.dt_next*(i/n)) for i in 1:n]
        function record(mid,s,L,lines,res,ledger)
            if p==1 && n<=4
                target,d=Titan.load_checkpoint(joinpath(window,"precision",string(n),"trial-$(s.step).h5"))
                @assert c==d && isequal(s,target)
            end
            save_checkpoint(joinpath(dir,"tr-only-$(s.step).h5"),mid,c)
        end
        advance_window(lit,root,dir,state,c,bc,goals,_->false;record_thermal=true,observe_stage=record)
        @assert _clock(state)==last(goals)
        laststate,d=Titan.load_checkpoint(joinpath(dir,"trial-$(state.step).h5"))
        @assert isequal(laststate,state) && d==c
        println("Verified final state ",p," ",n)
        flush(stdout)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    coupled(ARGS[1:3]...,parse(Int,ARGS[4]),Symbol(ARGS[5]),parse.(Int,ARGS[6:end]))
end
