# Compare two independently generated one-step trials. Only the cost
# and reported linear direction norm may change in the joint check.
include("check_stream_lw_path.jl")

function verify_preconditioner(lit,root,pin,schedule,series,control,trial,out)
    verify_cloud_inputs(root,pin,0,23)
    base=stream_contract(root,pin,schedule,128,true)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    reference=lw_trial_contract(base,control,cfg,:partition)
    changed=method_contract(lw_trial_contract(base,trial,cfg,:partition),
                            ("lw_angular_preconditioner.jl",))
    a=only(energy_rows(joinpath(control,"steps.csv")))
    b=only(energy_rows(joinpath(trial,"steps.csv")))
    @assert all(getproperty(a,key)==getproperty(b,key) for key in keys(a)
                if key ∉ (:gmres,:calls))
    k=parse(Int,a.step)
    seed=native_trial(series,k-1,base)
    geo=Rays.geometry(seed.st.r)
    mkdir(out)
    x=inspect_leg(out,control,reference,seed,geo,:partition,cfg,bc)
    y=inspect_leg(out,trial,changed,seed,geo,:angular,cfg,bc)
    matched(out,k,:partition,x,:angular,y)
    @assert isequal(x.state.st,y.state.st) && isequal(x.state.data,y.state.data)
    left=native_trial(control,k,reference)
    right=native_trial(trial,k,changed)
    for field in ("h","χ","q","bath","angular_sha256")
        @assert isequal(left.data[field],right.data[field])
    end
    for name in ("block","shells","material")
        @assert read(joinpath(control,name*".csv"))==read(joinpath(trial,name*".csv"))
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
    predictor=sum(r->parse(Int,r.gmres),material)
    checks=sum(r->parse(Int,r.iterations),directions)
    @assert predictor+checks==parse(Int,b.gmres)
    original=parse(Int,a.gmres)-predictor
    Experiment.append_row(joinpath(out,"work.csv"),
        (;step=k,predictor,original,checks,extra_jv=length(directions),
          control_calls=parse(Int,a.calls),trial_calls=parse(Int,b.calls)))
    verify_cloud_inputs(root,pin,0,23)
end

length(ARGS)==8 || error("Expected TABLES RUN PIN SCHEDULE REFERENCE CONTROL TRIAL OUT")
verify_preconditioner(ARGS...)
