# Check the first material state and the full history at a matched
# final clock. One invocation for each independent trial.
include("check_stream_energy.jl")
include("../scripts/lw_moment_test.jl")
using ForwardDiff: value

function incoming_contract(contract,trial,cfg,mode)
    c=method_contract(contract,("cloud_lw_certificate.jl","lw_moment_test.jl","lw_probe_source.jl"))
    source=mode==:matched ? "matched" : "original"
    c["trial"]=Dict("iterate"=>true,"incoming"=>true,"source"=>source)
    incoming=energy_rows(joinpath(trial,"incoming.csv"))
    repeat=energy_rows(joinpath(trial,"verification.csv"))
    for (a,b) in zip(incoming,repeat)
        @assert (a.step,a.solve,a.theta)==(b.step,b.solve,b.theta)
        tol=cfg.solver.newton_tol
        @assert parse(Float64,a.tol)==tol
        peak=max(parse(Float64,a.norm),parse(Float64,a.trueres))
        ok=parse(Bool,a.admissible) && max(peak,parse(Float64,a.dmax))<=tol
        @assert ok==parse(Bool,a.ok)
        if ok
            @assert a.dmax==b.dmax && peak==parse(Float64,b.trueres)
            @assert b.after=="1" && b.status=="resolved"
        end
    end
    @assert length(incoming)==length(repeat)>0
    c
end

function lw_trial_contract(base,trial,cfg,mode)
    c=method_contract(base,("cloud_stream_lw_trial.jl","cloud_gas_rows.jl",
                            "stream_lw_block.jl","stream_lw_response.jl"))
    if mode==:iterate
        c["trial"]=Dict("iterate"=>true)
        return c
    end
    c=incoming_contract(c,trial,cfg,mode)
    if mode in (:endpoint,:partition)
        c=method_contract(c,("cloud_lw_endpoint.jl",))
        mode==:partition && (c=method_contract(c,("cloud_lw_partition.jl",)))
    end
    c
end

function install_matched_snapshot()
    # The trial changes only the group's angular source. A snapshot
    # evaluates the thin tie without advancing the IR field a second time.
    file=joinpath(pkgdir(Titan),"src","hydro","ResidualAssembly.jl")
    @assert Experiment.digest(file)=="d500000c65672243c8e7ca0d2ca4631f8f73311ecd67936f67097b4397bbba66"
    src=read(file,String)
    body=src[first(findfirst("function residual!(",src)):end]
    Base.include_string(Titan.Residuals,adjust_moments(body),file)
end

function window(lit,root,pin,schedule,series,trial,out,mode,target)
    verify_cloud_inputs(root,pin,0,23)
    base=stream_contract(root,pin,schedule,128,true)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    records=energy_rows(joinpath(trial,"steps.csv"))
    start=parse(Int,first(records).step)
    seed=native_trial(series,start-1,base)
    geo=Rays.geometry(seed.st.r)
    mkdir(out)
    if mode==:growth
        contract=method_contract(base,("cloud_stream_growth.jl","cloud_stream_growth_window.jl",
                                       "cloud_error_terms.jl","cloud_refinement.jl"))
        steps=joinpath(series,"steps.csv")
        contract["trial"]=Dict("policy"=>"growth","steps"=>Experiment.digest(steps),"target"=>target)
        decisions=energy_rows(joinpath(trial,"growth.csv"))
        stages=energy_rows(joinpath(trial,"lines.csv"))
        @assert length(decisions)==length(records) && length(stages)==2length(records)
        for (i,(r,d)) in enumerate(zip(records,decisions))
            a,b=stages[2i-1:2i]
            @assert a.step==b.step==r.step==d.step
            @assert (a.stage,b.stage)==("midpoint","endpoint")
            @assert max(parse(Int,a.newton),parse(Int,b.newton))==parse(Int,d.it)
            @assert maximum(parse.(Float64,(a.thermal,b.thermal,a.relative,b.relative)))==parse(Float64,r.balance)
        end
        # Only the proposed duration can differ at the first endpoint.
        ref=native_trial(series,start,base)
        firststep=native_trial(trial,start,contract)
        x=copy(firststep.st)
        x.dt_next=ref.st.dt_next
        @assert isequal(x,ref.st)
        @assert all(isequal(ref.data[key],firststep.data[key]) for key in
                    ("h","χ","q","bath","angular_sha256"))
        @assert firststep.st.dt_next==firststep.st.dt*parse(Float64,first(decisions).factor)
    elseif mode in (:iterate,:incoming,:matched,:endpoint,:partition)
        contract=lw_trial_contract(base,trial,cfg,mode)
        @assert start<=target && length(records)==1
        checks=energy_rows(joinpath(trial,"verification.csv"))
        @assert Set(parse(Float64,r.theta) for r in checks)==Set((0.5,1.0))
        if mode in (:endpoint,:partition)
            log=energy_rows(joinpath(trial,"material.csv"))
            @assert getproperty.(log,:solve)==unique(r.solve for r in checks)
            for a in log
                b=first(r for r in checks if r.solve==a.solve)
                @assert a.converged=="true" && (a.step,a.theta,a.niters)==(b.step,b.theta,b.before)
                path=joinpath(trial,"initial-$(a.solve)")
                @assert isdir(path)==(a.theta=="1.0")
                if isdir(path)
                    estimate=last(energy_rows(joinpath(path,"block.csv")))
                    @assert (estimate.step,estimate.solve,estimate.theta)==(a.step,a.solve,a.theta)
                    @assert estimate.status=="resolved"
                end
            end
        end
        material=0
        for solve in unique(r.solve for r in checks)
            group=filter(r->r.solve==solve,checks)
            @assert last(group).status=="resolved"
            work=parse(Int,first(group).before)+sum(parse(Int,r.after) for r in group)
            @assert work<=cfg.solver.newton_max_iter
            material+=work
        end
        @assert material==parse(Int,only(records).niters)
    else
        error("Expected growth, iterate, incoming, matched, endpoint or partition")
    end
    a=inspect_path(out,start,:original,series,base,seed,geo,target-start+1)
    b=inspect_path(out,start,mode,trial,contract,seed,geo,length(records))
    matched(out,start,:original,a,mode,b)
    check_lw(out,a.state.st.step,:original,a.state.st,cfg,bc)
    if mode==:matched
        install_matched_snapshot()
        Base.invokelatest(check_lw,out,b.state.st.step,:matched,b.state.st,cfg,bc)
    else
        check_lw(out,b.state.st.step,mode,b.state.st,cfg,bc)
    end
    verify_cloud_inputs(root,pin,0,23)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==9 || error("Expected TABLES RUN PIN SCHEDULE SERIES TRIAL OUT MODE TARGET")
    window(ARGS[1:7]...,Symbol(ARGS[8]),parse(Int,ARGS[9]))
end
