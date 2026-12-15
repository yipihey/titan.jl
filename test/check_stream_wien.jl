# Verify single-step trials with a different active set. A trial that
# accepts the original duration can span two shorter reference steps.
include("check_fluence_trial.jl")

function verify_candidate(root,pin,schedule,control,trial,out;matched)
    verify_cloud_inputs(root,pin,0,23)
    base=stream_contract(root,pin,schedule,128,true)
    contract=deepcopy(base)
    files=["cloud_stream_wien.jl","cloud_gas_rows.jl"]
    matched && push!(files,"cloud_stream_wien_matched.jl")
    for name in files
        contract["methods"][name]=Experiment.digest(joinpath(@__DIR__,"..","scripts",name))
    end
    reference=Dict(parse(Int,x[1])=>x for x in (split(r,',') for r in
                   readlines(joinpath(control,"steps.csv"))[2:end]))
    mkdir(out)
    for row in readlines(joinpath(trial,"comparison.csv"))[2:end]
        k,extra,laststep,same,angular,ΔT,Δρ,Δx,Δu=split(row,',')
        step,stop=parse(Int,k),parse(Int,laststep)
        dir=joinpath(trial,k)
        events=joinpath(dir,"events.csv")
        changes=isfile(events) ? readlines(events)[2:end] : String[]
        @assert length(changes)==parse(Int,extra)
        seed=native_trial(control,step-1,base)
        cfg=seed.cfg
        @assert cfg.radiation.edges_ev[2:3]==[11.2,13.58993546844375]
        for event in changes
            cell,g,predictor,d,residual,weight,scale,tol=split(event,',')
            @assert 1<=parse(Int,cell)<=seed.st.nz && 1<=parse(Int,g)<=cfg.radiation.ngroups
            x,r,w,s,t=parse.(Float64,(d,residual,weight,scale,tol))
            @assert abs(x)>50 || (parse(Bool,predictor) && !isfinite(x))
            @assert 0<=w<=1e-8 && t==cfg.solver.newton_tol
            @assert abs(r)*w<=0.05*t*(s>0 ? s : 1.)
        end
        geo=Rays.geometry(seed.st.r)
        b=verify_endpoint(dir,step,contract,from_anchor(seed,geo),geo,seed)
        t=split(only(readlines(joinpath(dir,"steps.csv"))[2:end]),',')
        @assert (b.st.time,b.st.time_lo,b.st.dt)==Tuple(parse.(Float64,t[2:4]))
        @assert parse(Float64,t[7])<=1.2 && parse(Float64,t[11])<=cfg.solver.h2_coupling_tol
        matched && @assert step==stop && b.st.dt==parse(Float64,reference[step][4])
        shift=sum(m["h"]*last(m["power_c"])-m["h"]*last(m["lab"]) for m in (b.data["1"],b.data["2"]))
        adjusted=parse(Float64,t[10])+shift
        counts=Dict(g=>count(e->parse(Int,split(e,',')[2])==g,changes) for g in 1:6)
        @assert sum(values(counts))==length(changes)
        Experiment.append_row(joinpath(out,"checked.csv"),
            (;step,b.st.dt,gmres=parse(Int,t[6]),adjusted,relative=abs(adjusted)/parse(Float64,t[9]),
              changes=length(changes),group3=counts[3],group6=counts[6],stop))
        if stop==0
            @assert all(r->Tuple(parse.(Float64,r[2:3]))!=(b.st.time,b.st.time_lo),values(reference))
            continue
        end
        @assert step<=stop<=step+1
        a=from_anchor(seed,geo)
        for i in step:stop
            a=verify_endpoint(control,i,base,a,geo,seed)
        end
        @assert (a.st.time,a.st.time_lo)==(b.st.time,b.st.time_lo)
        @assert isequal(a.st,b.st)==parse(Bool,same)
        @assert (angular_digest(a.old)==angular_digest(b.old))==parse(Bool,angular)
        diff=compare_ends(a,b)
        temp=maximum(abs,(b.st.T.-a.st.T)./a.st.T)
        @assert (temp,diff.rho_rel,diff.hydrogen,diff.u)==Tuple(parse.(Float64,(ΔT,Δρ,Δx,Δu)))
        # The largest group-3 change is a direct test on the affected band.
        before,after=a.st.E[3,:],b.st.E[3,:]
        record=(;step,stop,reference_gmres=sum(parse(Int,reference[i][6]) for i in step:stop),
                gmres=parse(Int,t[6]),T_rel=temp,LW_ref=maximum(before),LW_trial=maximum(after),
                LW_delta=maximum(abs,before.-after),diff...)
        Experiment.append_row(joinpath(out,"matched.csv"),record)
    end
end

matched=!isempty(ARGS) && first(ARGS)=="--matched"
matched && popfirst!(ARGS)
length(ARGS)==6 || error("Expected [--matched] ROOT PIN SCHEDULE CONTROL TRIAL OUT")
verify_candidate(ARGS...;matched)
