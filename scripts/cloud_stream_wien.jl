# Isolate only the extra radiation-energy direction constraint from
# 5c940226. Start each test independently on an original angular state.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Run in a fresh process")
length(ARGS)>=7 || error("Expected TABLES RUN PIN SCHEDULE CONTROL OUT STEP...")
driver=joinpath(@__DIR__,"cloud_ir_coupled.jl")
src=read(driver,String)
bytes2hex(sha256(src))=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde" ||
    error("Review transport and recording hooks")
body=first(split(src,"if ARGS==[\"--test\"]"))
resume="st,s,history=read_stream(resume,cfg,initial,contract)"
count(resume,body)==1 || error("Unexpected restart")
Base.include_string(Main,replace(body,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh Julia process\")"=>"",
    resume=>resume*"\n        mark_wien!(contract)"),driver)
include("cloud_gas_rows.jl")

function mark_wien!(contract)
    for name in ("cloud_stream_wien.jl","cloud_gas_rows.jl")
        contract["methods"][name]=Experiment.digest(joinpath(@__DIR__,name))
    end
    contract
end

const events=NamedTuple[]
function candidate(k,g,tol,q,threshold,d,residual,old_q,weight,scale,cap,predictor,outward)
    Titan.NewtonKrylov._at_floor(q,threshold,d,residual,old_q,weight,scale,cap,predictor,outward) &&
        return true
    # Use the candidate's fixed residual cap only for the added branch.
    # Preserve the existing predicate on every other direction.
    if old_q!==nothing && weight<=1e-8 && (abs(d)>50 || (predictor && !isfinite(d))) &&
        weight*abs(residual)<=0.05*tol*(scale>0 ? scale : 1.)
        push!(events,(;k,g,predictor,d,residual,weight,scale,tol))
        return true
    end
    false
end

function install_wien(root)
    for name in ("_augment_active_floor_mask!","_apply_active_floor_projection!")
        file,body=source_function(root,"solver/ActiveSet.jl",name;
            supported=("1cfef50223687b4fdfdfc9eb099292ee5d865a8c8e4f2fcc29966d55cd1d8238",))
        marker="_at_floor(st.E[g, k],"
        count(marker,body)==1 || error("Unexpected energy projection")
        Base.include_string(Titan.NewtonKrylov,
            replace(body,marker=>"Main.candidate(k,g,tol,st.E[g, k],"),file)
    end
end

function wien_step(lit,root,pin,schedule,control,out,k)
    dir=joinpath(out,string(k))
    empty!(events)
    run_cloud(lit,root,pin,schedule,dir,128,true,k,joinpath(control,"checkpoint-$(k-1)"))
    for row in events
        Experiment.append_row(joinpath(dir,"events.csv"),row)
    end
    base=stream_contract(root,pin,schedule,128,true)
    _,cfg,_=Experiment.restore(root;exact_runtime=true)
    initial=archived_cloud_state(root,cfg,0)
    a,sa,_=read_stream(joinpath(dir,"checkpoint-$k"),cfg,initial,mark_wien!(deepcopy(base)))
    rows=[split(r,',') for r in readlines(joinpath(control,"steps.csv"))[2:end]]
    match=findfirst(r->Tuple(parse.(Float64,r[2:3]))==_clock(a),rows)
    if isnothing(match)
        result=(;reference=0,same_state=false,same_angular=false,T_rel=NaN,rho_rel=NaN,xH2=NaN,u=NaN)
    else
        reference=parse(Int,rows[match][1])
        b,sb,_=read_stream(joinpath(control,"checkpoint-$reference"),cfg,initial,base)
        @assert _clock(a)==_clock(b)
        result=(;reference,same_state=isequal(a,b),same_angular=angular_digest(sa.old)==angular_digest(sb.old),
            T_rel=maximum(abs,(a.T.-b.T)./b.T),rho_rel=maximum(abs,(a.rho.-b.rho)./b.rho),
            xH2=maximum(abs,a.x_chem[I_H2,:].-b.x_chem[I_H2,:]),u=maximum(abs,a.u.-b.u))
    end
    Experiment.append_row(joinpath(out,"comparison.csv"),(;step=k,extra=length(events),result...))
end

use_ray_rows!(ARGS[2])
install_wien(ARGS[2])
mkdir(ARGS[6])
for k in parse.(Int,ARGS[7:end])
    Base.invokelatest(wien_step,ARGS[1:6]...,k)
end
