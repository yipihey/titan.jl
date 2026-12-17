# A continuous trial with fresh angular group selection on every step.
# The production solver, line adjustments and controller remain unchanged.
include("cloud_krylov_trace.jl")

function install_window(root)
    file,body=source_function(root,"solver/GMRES.jl","_gmres_solve!";
        supported=("e331490899eeee2c8832d0b5d9a9e50e910c46ca5f3795a5c8b00b31cf2b7995",))
    direct="direct = sqrt(dotω(w, w)) / β"
    @assert count(direct,body)==1
    # No Arnoldi-vector diagnostics in the timing comparison. Read the
    # checked residual that the angular preconditioner already computes.
    extra="""
        Main.call_id[] += 1
        Main.finish_trace(θ,dt,rtol,angular,precond_scale,row_precond_scale,k_used,relres,direct)
        Main.pick_group(w,ωe,L,direct,rtol)
    """
    Base.include_string(Titan.NewtonKrylov,replace(body,direct=>direct*"\n"*extra),file)
    test_second_group(root)
end

function begin_step(step,trial)
    current[]=step
    choose[]=trial
    first_check[]=true
    selected[]=3
    empty!(choices)
    empty!(calls)
end

function observer(dir,trial)
    function observe(st,nk)
        @assert st.step==current[]
        if choose[]
            pick=only(choices)
            @assert pick.id==calls[1].id
            Experiment.append_row(joinpath(dir,"choices.csv"),pick)
        end
        for row in calls
            Experiment.append_row(joinpath(dir,"direct.csv"),row)
        end
        begin_step(st.step+1,trial)
    end
end

function window(lit,root,out,first,last,checkstep)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && first+1<checkstep<last
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    @assert cfg.solver.precond_lw && cfg.radiation.reconstruct_ir
    state=archived_cloud_state(root,cfg,first-1)
    warm=archived_cloud_state(root,cfg,first)
    goal=_clock(archived_cloud_state(root,cfg,last))
    mkdir(out)
    dir=mkdir(joinpath(out,"adaptive"))
    begin_step(first,false)
    advance_window(lit,root,dir,state,cfg,bc,[_clock(warm),goal],i->i==1;
                   balanced=true,observe=observer(dir,true))
    @assert _clock(state)==goal
    # The same candidate step must survive a checkpoint round trip,
    # with new line and Krylov workspaces. Keep the original end target.
    trial(i)=Titan.load_checkpoint(joinpath(dir,"trial-$i.h5"))
    anchor,a=trial(checkstep-1)
    expected,b=trial(checkstep)
    @assert cfg==a==b
    path=mkdir(joinpath(out,"restart"))
    begin_step(checkstep,true)
    advance_window(lit,root,path,anchor,cfg,bc,[goal],_->false;
                   balanced=true,through=checkstep,observe=observer(path,true))
    @assert isequal(anchor,expected)
end

@assert Base.isprecompiled(Base.PkgId(Titan))
install_window(ARGS[2])
Base.invokelatest(window,ARGS[1:3]...,parse.(Int,ARGS[4:6])...)
