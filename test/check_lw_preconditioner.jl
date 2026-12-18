# Compare two independently generated trials at each accepted step.
# Only work and unused linear directions may change in the joint check.
include("check_stream_lw_path.jl")

function verification_bytes(path)
    packed = path * ".xz"
    isfile(packed) || return read(path)
    ispath(path) && error("Ambiguous verification records for $path")
    read(`xz -dc -- $packed`)
end

function verify_preconditioner(lit,root,pin,schedule,series,control,trial,out,target=nothing)
    verify_cloud_inputs(root,pin,0,23)
    base=stream_contract(root,pin,schedule,128,true)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    reference=lw_trial_contract(base,control,cfg,:partition)
    changed=method_contract(lw_trial_contract(base,trial,cfg,:partition),
                            ("lw_angular_preconditioner.jl",))
    controls=energy_rows(joinpath(control,"steps.csv"))
    trials=energy_rows(joinpath(trial,"steps.csv"))
    @assert length(controls)==length(trials)>0
    if isnothing(target)
        @assert length(controls)==1
    else
        function interval(c)
            contract=method_contract(c,("cloud_refinement.jl","partition_interval.jl"))
            merge!(contract["trial"],Dict("target"=>parse(Int,target),
                "steps"=>Experiment.digest(joinpath(series,"steps.csv"))))
            contract
        end
        reference=interval(reference)
        changed=interval(changed)
        goal=only(r for r in energy_rows(joinpath(series,"steps.csv")) if r.step==target)
        @assert (last(controls).time,last(controls).time_lo)==(goal.time,goal.time_lo)
    end
    k=parse(Int,first(controls).step)
    seed=native_trial(series,k-1,base)
    geo=Rays.geometry(seed.st.r)
    mkdir(out)
    x=inspect_leg(out,control,reference,seed,geo,:partition,cfg,bc)
    y=inspect_leg(out,trial,changed,seed,geo,:angular,cfg,bc)
    matched(out,k,:partition,x,:angular,y)
    for name in ("block","shells","material")
        @assert verification_bytes(joinpath(control,name*".csv")) ==
                verification_bytes(joinpath(trial,name*".csv"))
    end
    # Audit all right-preconditioned GMRES calls. A direct Jv at each
    # returned direction must meet the actual tolerance for that call.
    material=energy_rows(joinpath(trial,"material.csv"))
    directions=energy_rows(joinpath(trial,"directions.csv"))
    @assert length(directions)==length(material)>0
    for (m,d) in zip(material,directions)
        @assert (m.step,m.solve,m.dt,m.theta)==(d.step,d.solve,d.dt,d.theta)
        @assert 0<parse(Float64,d.beta)<Inf && parse(Int,d.iterations)>0
        tol=parse(Float64,d.rtol)
        @assert 0<tol<=cfg.solver.gmres_tol
        @assert all(0<=parse(Float64,v)<=tol for v in (d.estimate,d.direct))
    end
    @assert Set(r.step for r in material)==Set(r.step for r in trials)
    for (a,b) in zip(controls,trials)
        @assert keys(a)==keys(b)
        @assert all(getproperty(a,key)==getproperty(b,key) for key in keys(a)
                    if key ∉ (:gmres,:calls))
        step=parse(Int,a.step)
        left=native_trial(control,step,reference)
        right=native_trial(trial,step,changed)
        @assert isequal(left.st,right.st) && left.cfg==right.cfg
        for field in ("h","χ","q","bath","angular_sha256")
            @assert isequal(left.data[field],right.data[field])
        end
        file="step-$step.h5"
        @assert isequal(h5open(read,joinpath(control,file)),h5open(read,joinpath(trial,file)))
        predictor=sum(parse(Int,r.gmres) for r in material if r.step==a.step)
        checks=sum(parse(Int,r.iterations) for r in directions if r.step==a.step)
        @assert predictor+checks==parse(Int,b.gmres)
        original=parse(Int,a.gmres)-predictor
        extra_jv=count(r->r.step==a.step,directions)
        control_calls,trial_calls=parse(Int,a.calls),parse(Int,b.calls)
        @assert trial_calls==control_calls-original+checks+extra_jv
        Experiment.append_row(joinpath(out,"work.csv"),
            (;step,predictor,original,checks,extra_jv,control_calls,trial_calls))
    end
    verify_cloud_inputs(root,pin,0,23)
end

length(ARGS) in (8,9) || error("Expected TABLES RUN PIN SCHEDULE REFERENCE CONTROL TRIAL OUT [TARGET]")
verify_preconditioner(ARGS...)
