# Replay the angular history and compare trajectories only at equal clocks.
include("check_fluence_trial.jl")

function trial_contract(base,name,steps,target)
    contract=deepcopy(base)
    names=name=="halves" ? ("cloud_stream_halves.jl","ir_flight.jl") :
        ("cloud_stream_growth.jl","ir_flight.jl","cloud_error_terms.jl","cloud_refinement.jl")
    for file in names
        contract["methods"][file]=Experiment.digest(joinpath(@__DIR__,"..","scripts",file))
    end
    contract["trial"]=Dict("policy"=>name,"steps"=>Experiment.digest(steps),"target"=>target)
    contract
end

fields_at(st)=(st.time,st.time_lo)
function replay(name,dir,contract,seed,geo,reference,out)
    prev=from_anchor(seed,geo)
    errors=lost=0.
    work=attempts=0
    for row in readlines(joinpath(dir,"steps.csv"))[2:end]
        k,t,lo,dt,_,gmres,err,_,escaped,imbalance,balance=split(row,',')
        step=parse(Int,k)
        if name=="reference"
            step<=seed.st.step && continue
            split(row,',')==reference[step] || error("Unexpected reference values")
        end
        step==prev.st.step+1 || error("Missing step")
        a=verify_endpoint(dir,step,contract,prev,geo,seed)
        @assert fields_at(a.st)==(parse(Float64,t),parse(Float64,lo))
        @assert a.st.dt==parse(Float64,dt) && parse(Float64,err)<=1.2
        @assert parse(Float64,balance)<=seed.cfg.solver.h2_coupling_tol
        @assert max(a.data["1"]["depth"],a.data["2"]["depth"])<=seed.cfg.radiation.flux_tie_lo
        if name in ("halves","quarters")
            coarse=reference[cld(step-73,2)+73]
            @assert 2*a.st.dt==parse(Float64,coarse[4])
            if iseven(step-73)
                @assert fields_at(a.st)==Tuple(parse.(Float64,coarse[2:3]))
            end
        end
        # The ledger integrates reconstructed lab flux. Substitute the
        # actual boundary term in the streaming energy equation.
        shift=sum(m["h"]*last(m["power_c"])-m["h"]*last(m["lab"]) for m in (a.data["1"],a.data["2"]))
        errors+=abs(parse(Float64,imbalance)+shift)
        lost+=parse(Float64,escaped)
        work+=parse(Int,gmres)
        attempts+=a.st.ctrl.n_reject_err-prev.st.ctrl.n_reject_err+
                  a.st.ctrl.n_reject_newton-prev.st.ctrl.n_reject_newton
        prev=a
        if name=="reference" && step==maximum(keys(reference))
            break
        end
    end
    st=prev.st
    @assert fields_at(st)==Tuple(parse.(Float64,reference[maximum(keys(reference))][2:3]))
    @assert !(name in ("halves","quarters")) || attempts==0
    Experiment.append_row(joinpath(out,"budget.csv"),(;name,st.step,st.time,st.time_lo,
        steps=st.step-73,retries=attempts,gmres=work,escaped_erg=lost,abs_imbalance_erg=errors,
        relative=errors/lost,central_K=st.T[1],central_rho=st.rho[1],central_H2=st.x_chem[I_H2,1]))
    prev
end

function differences(path,name,fine,endpoint)
    @assert fields_at(fine.st)==fields_at(endpoint.st)
    t=maximum(abs,(endpoint.st.T.-fine.st.T)./fine.st.T)
    ir=maximum(abs,endpoint.data["2"]["scalar"].-fine.data["2"]["scalar"])
    Experiment.append_row(path,(;name,T_rel=t,scalar_excess=ir,compare_ends(fine,endpoint)...))
end

function audit_growth(root,pin,schedule,archive,control,variants,half,steps,target,out,quarter=nothing)
    verify_cloud_inputs(root,pin,0,23)
    base=stream_contract(root,pin,schedule,128,true)
    seed=native_trial(archive,73,base)
    geo=Rays.geometry(seed.st.r)
    rows=[split(s,',') for s in readlines(steps)[2:end]]
    reference=Dict(parse(Int,r[1])=>r for r in rows if 73<parse(Int,r[1])<=target)
    @assert length(reference)==target-73>0
    mkdir(out)
    run(name,path)=replay(name,path,name=="reference" ? base : trial_contract(base,name,steps,target),
                          seed,geo,reference,out)
    fine=run("halves",half)
    path=joinpath(out,"vs_quarters.csv")
    if quarter!==nothing
        durations=joinpath(half,"steps.csv")
        halfrows=Dict(parse(Int,r[1])=>r for r in
            (split(s,',') for s in readlines(durations)[2:end]))
        @assert length(halfrows)==2*length(reference)
        contract=trial_contract(base,"halves",durations,fine.st.step)
        finest=replay("quarters",quarter,contract,seed,geo,halfrows,out)
        differences(path,"halves",finest,fine)
    end
    for name in ("reference","growth","hold")
        endpoint=run(name,name=="reference" ? control : joinpath(variants,name))
        differences(joinpath(out,"differences.csv"),name,fine,endpoint)
        quarter===nothing || differences(path,name,finest,endpoint)
    end
end

length(ARGS) in (10,11) || error("Expected RUN PIN SCHEDULE SEED CONTROL VARIANTS HALVES STEPS TARGET OUT [QUARTERS]")
audit_growth(ARGS[1:8]...,parse(Int,ARGS[9]),ARGS[10:end]...)
