# Check the accepted states with the original solver and independently
# recomputed thin fluxes. Replay the mixed angular history separately.
include("check_lw_pulse.jl")

function guarded(lit,root,pin,schedule,project,basepath,case,trial,out)
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    base=stream_contract(root,pin,schedule,128,true)
    steps=energy_rows(joinpath(trial,"steps.csv"))
    first_step=Dict("pulse"=>171,"warm"=>200,"mixed"=>231)[case]
    last_step=parse(Int,last(steps).step)
    @assert parse.(Int,getproperty.(steps,:step))==collect(first_step:last_step)
    prior=first_step-1
    path=joinpath(basepath,case=="pulse" ? "through170" : case=="warm" ? "through200" : "through230")
    seed=native_trial(path,prior,base)
    @assert seed.cfg==cfg
    parent=joinpath(path,"checkpoint-$prior")
    design=case=="mixed" ? mixed_trial_contract(base,230) : base
    c=native_contract(design,project,parent)
    c=method_contract(c,("lw_predictor_guard.jl",))
    c["trial"]["lw_prediction_dose"]=true
    mkdir(out)
    if case=="warm"
        c=method_contract(c,("native_lw_window.jl",))
        c["trial"]["last_step"]=last_step
        inspect_leg(out,trial,c,seed,Rays.geometry(seed.st.r),:warm,cfg,bc)
    elseif case=="pulse"
        c=method_contract(c,("lw_pulse.jl",))
        c["pulse"]=Dict("parent"=>seed.digest,"driver"=>"cloud_lw_native.jl","exposure"=>0.1,"parts"=>1)
        input=pulse_seed(trial,seed,cfg,c,:pulse,out)
        p=pulse_end(trial,:pulse,input,c,seed,cfg,bc,out)
        original=joinpath(basepath,"through210","pulse","full")
        reference=native_trial(original,171,TOML.parsefile(joinpath(original,"input.toml"));prefix="synthetic")
        @assert isequal(p.state.st,reference.st)
        @assert angular_digest(p.state.old)==reference.data["angular_sha256"]
    else
        c=method_contract(c,("ir_mixed_lw.jl",))
        for k in first_step:last_step
            packet=native_trial(trial,k,c)
            @assert packet.cfg==cfg && packet.st.step==k
            faces=check_lw(out,k,:mixed,packet.st,cfg,bc)
            @assert all(x->x.bath==0 && isfinite(x.relative),faces)
        end
    end
    for r in energy_rows(joinpath(out,"band.csv"))
        @assert parse(Int,r.violations)==0
        @assert parse(Float64,r.relative)<=cfg.solver.newton_tol
    end
    verify_cloud_inputs(root,pin,0,23)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==9 || error("Expected TABLES RUN PIN SCHEDULE LW_PROJECT RESTART CASE TRIAL OUT")
    guarded(ARGS...)
end
