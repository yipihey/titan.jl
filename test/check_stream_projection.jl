# Recompute angular histories from the reference seed for every branch.
# No comparison across unmatched clocks, even when the step index agrees.
include("check_fluence_trial.jl")

function method_contract(base,files)
    c=deepcopy(base)
    for name in files
        c["methods"][name]=Experiment.digest(joinpath(@__DIR__,"..","scripts",name))
    end
    c
end

function check_search(dir)
    attempts=Set{Tuple{Int,Int}}()
    accepted=Set{Tuple{Int,Int}}()
    counts=Int[]
    for name in ("search.csv","decreases.csv")
        file=joinpath(dir,name)
        n=0
        if isfile(file)
            for line in readlines(file)[2:end]
                r=split(line,',')
                key=Tuple(parse.(Int,r[2:3]))
                @assert !(key in accepted)
                name=="decreases.csv" && @assert key in attempts
                push!(attempts,key)
                merit0,alpha,merit,limit=parse.(Float64,r[[8,13,14,15]])
                @assert 0<alpha<=1 && limit==(1-1e-4*alpha)*merit0
                passed=isfinite(merit) && merit<merit0 && merit<=limit
                @assert passed==parse(Bool,r[16])
                if passed
                    push!(accepted,key)
                    n+=1
                end
            end
        end
        push!(counts,n)
    end
    (;attempts=length(attempts),projected=counts[1],refit=counts[2])
end

# Compare the same interval irrespective of the number of substeps.
function inspect_path(out,k,mode,dir,contract,seed,geo,n)
    state=from_anchor(seed,geo)
    getrows(name)=Dict(parse(Int,r[1])=>r for r in
        (split(x,',') for x in readlines(joinpath(dir,name*".csv"))[2:end]))
    steps=getrows("steps")
    restart=getrows("restart")
    gmres=newton=transfers=failures=retries=0
    signed=absolute=escaped=0.
    for j in k:k+n-1
        state=verify_endpoint(dir,j,contract,state,geo,seed)
        r=steps[j]
        s=restart[j]
        @assert (state.st.time,state.st.time_lo,state.st.dt)==Tuple(parse.(Float64,r[2:4]))
        @assert parse(Float64,r[7])<=1.2 && parse(Float64,r[11])<=seed.cfg.solver.h2_coupling_tol
        @assert s[9]==angular_digest(state.old)
        newton+=parse(Int,r[5])
        gmres+=parse(Int,r[6])
        transfers+=parse(Int,s[3])
        failures+=parse(Int,s[5])
        retries+=parse(Int,s[6])
        escaped+=parse(Float64,r[9])
        shift=sum(m["h"]*last(m["power_c"])-m["h"]*last(m["lab"])
                  for m in (state.data["1"],state.data["2"]))
        adjusted=parse(Float64,r[10])+shift
        signed+=adjusted
        absolute+=abs(adjusted)
    end
    st=state.st
    trial=mode in (:control,:fixed,:free)
    search=trial ? check_search(dir) : (;attempts=missing,projected=missing,refit=missing)
    trial && mode==:control && @assert search.attempts==0
    if trial
        # Both free proposals converged in the stage solver before
        # failing the time-error test. Include their work in the total.
        stages=split.(readlines(joinpath(dir,"stages.csv"))[2:end],',')
        @assert n==1 && failures==0 && length(stages)==2*(1+retries)
        @assert sum(parse(Int,r[9]) for r in stages)==gmres
        @assert sum(parse(Int,r[8]) for r in stages[end-1:end])==newton
        @assert maximum(max(parse(Float64,r[6]),parse(Float64,r[7]))
                        for r in stages[end-1:end])==parse(Float64,steps[k][11])
        for (i,r) in enumerate(stages)
            @assert parse(Int,r[1])==k && parse(Bool,r[5])
            @assert parse(Float64,r[4])==(isodd(i) ? 0.5 : 1.)
            @assert max(parse(Float64,r[6]),parse(Float64,r[7]))<=seed.cfg.solver.h2_coupling_tol
        end
        retained=sum(parse(Int,r[9]) for r in stages[end-1:end])
        gas=maximum(parse(Float64,r[16]) for r in stages[end-1:end])
        Experiment.append_row(joinpath(out,"work.csv"),(;step=k,mode,gmres,retained,
            discarded=gmres-retained,gas,search...))
    end
    peak,zone=findmax(st.E[3,:])
    Experiment.append_row(joinpath(out,"checked.csv"),
        (;step=k,mode,n,st.time,st.time_lo,newton,gmres,transfers,failures,retries,search...,
          escaped,signed,relative=absolute/escaped,peak,zone))
    (;state,escaped)
end

function matched(out,k,refname,a,mode,b)
    x,y=a.state,b.state
    @assert (x.st.time,x.st.time_lo)==(y.st.time,y.st.time_lo)
    diff=compare_ends(x,y)
    change=maximum(abs,x.st.E[3,:].-y.st.E[3,:])
    Experiment.append_row(joinpath(out,"matched.csv"),
        (;step=k,reference=refname,mode,T_rel=maximum(abs,(y.st.T.-x.st.T)./x.st.T),
          escaped_rel=(b.escaped-a.escaped)/a.escaped,LW_delta=change,diff...))
end

function audit(root,pin,schedule,control,projected,guard,halves,quarters,out,steps)
    verify_cloud_inputs(root,pin,0,23)
    base=stream_contract(root,pin,schedule,128,true)
    mkdir(out)
    for k in steps
        seed=native_trial(control,k-1,base)
        @assert seed.cfg.radiation.edges_ev[2:3]==[11.2,13.58993546844375]
        geo=Rays.geometry(seed.st.r)
        reference=only(filter(s->startswith(s,"$k,"),readlines(joinpath(control,"steps.csv"))))
        dt=parse(Float64,split(reference,',')[4])
        inspect(mode,path,c,n=1)=inspect_path(out,k,mode,path,c,seed,geo,n)
        original=inspect(:original,control,base)
        candidates=[:original=>original]
        for mode in (:control,:fixed,:free)
            c=method_contract(base,("cloud_stream_projection.jl","cloud_krylov_projection.jl",
                "cloud_projection_rescue.jl","cloud_newton_trace.jl","cloud_gas_rows.jl"))
            c["trial"]=Dict("mode"=>string(mode),"cap"=>mode==:free ? Inf : dt)
            b=inspect(mode,joinpath(projected,string(k),string(mode)),c)
            if mode==:control
                @assert isequal(b.state.data,original.state.data)
                @assert all(iszero,values(compare_ends(original.state,b.state)))
            end
            mode==:free && b.state.st.dt!=dt && continue
            push!(candidates,mode=>b)
        end
        c=method_contract(base,("cloud_stream_wien.jl","cloud_gas_rows.jl","cloud_stream_wien_matched.jl"))
        push!(candidates,:wien=>inspect(:wien,joinpath(guard,string(k)),c))
        for (n,mode,dir) in ((2,:half,halves),(4,:quarter,quarters))
            dir=="-" && continue
            folder=joinpath(dir,string(k))
            # The strict trial in 28599c63 aborts if the controller
            # subdivides again. The adaptive trial can use extra steps.
            source="cloud_stream_subdivide.jl"
            c=method_contract(base,(source,"cloud_refinement.jl"))
            digest="6ab0c474687c11b9410389da3cd7ef86ad1d5ec2ace6f1ff446420352eeabe7f"
            firstfile=joinpath(folder,"checkpoint-$k","stream.h5")
            saved=h5open(f->TOML.parse(read(f,"contract")),firstfile)
            strict=saved["methods"][source]==digest
            if strict
                c=deepcopy(base)
                c["methods"][source]=digest
            end
            c["trial"]=Dict("parts"=>n,"step"=>k,"reference"=>bytes2hex(sha256(reference)))
            records=readlines(joinpath(folder,"steps.csv"))[2:end]
            @assert !strict || length(records)==n
            goal=clock=(seed.st.time,seed.st.time_lo)
            count=0
            for record in records
                clock==goal && (goal=Titan.State.clock_after(goal...,dt/n); count+=1)
                clock=Tuple(parse.(Float64,split(record,',')[2:3]))
                @assert clock<=goal
            end
            @assert count==n && goal==clock==(original.state.st.time,original.state.st.time_lo)
            push!(candidates,mode=>inspect(mode,folder,c,length(records)))
        end
        for (refname,a) in candidates
            refname in (:original,:quarter) || continue
            for (mode,b) in candidates
                refname==mode || matched(out,k,refname,a,mode,b)
            end
        end
    end
end

length(ARGS)>=10 || error("Expected RUN PIN SCHEDULE ORIGINAL PROJECTED GUARD HALF QUARTER OUT STEP...")
audit(ARGS[1:9]...,parse.(Int,ARGS[10:end]))
