# Fixed-source continuation from the prior Newton-check experiment.
# Compare identical proposals, or subdivide the first proposal using
# the public timestep cap. Never change the accepted seed or its clock.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use an isolated process")
length(ARGS)==9 || error("Expected TABLES RUN PIN SCHEDULE WINDOW OUT FIRST LAST DIVISOR")
const divisor=parse(Int,pop!(ARGS))
@assert divisor>=1
const predictor=joinpath(@__DIR__,"cloud_lw_predict.jl")
@assert bytes2hex(sha256(read(predictor)))=="e8928f0ead98501a303838103fa83b08393c429c3823f4fd6ad28b4d271349c2"
# Reuse the exact incoming check, split derivative, and predictor. Only
# change the source selection and instrument the first/failed probes.
prefix=first(split(read(predictor,String),"Base.invokelatest(run_cloud,"))
Base.include_string(Main,replace(prefix,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use an isolated process\")"=>"",
    "push!(ARGS,\"matched\")"=>"push!(ARGS,\"original\")",
    "elapsed=@timed start_probe("=>"elapsed=@timed retry_probe("),predictor)
include("stream_lw_midpoint.jl")
const first_dt=Ref(NaN)

function read_window(path,cfg,initial,contract)
    parent=deepcopy(contract)
    mark_lw!(parent)
    for f in ("cloud_lw_predict.jl","lw_formal_guess.jl")
        pop!(parent["methods"],f)
    end
    file="cloud_lw_window.jl"
    parent["methods"][file]=Experiment.digest(joinpath(@__DIR__,file))
    saved=read_stream(path,cfg,initial,parent)
    @assert saved[1].step==first_step-1
    first_dt[]=saved[1].dt_next
    mark_lw!(contract)
    for f in (basename(@__FILE__),"stream_lw_midpoint.jl",file)
        contract["methods"][f]=Experiment.digest(joinpath(@__DIR__,f))
    end
    contract["trial"]["divisor"]=divisor
    saved
end

function retry_probe(pass,x,cfg,bc,solve,dir,budget,method;mid)
    if solve==1 && pass==1
        @assert x.theta==0.5 && x.dt==GAMMA*(first_dt[]/divisor)
        lw_probe(x,cfg,bc,solve,mkdir(joinpath(dir,"before")),0,method;mid)
    end
    Experiment.append_row(joinpath(folder,"proposals.csv"),
        (;step=x.st.step+1,solve,pass,x.theta,x.dt,proposal=first_dt[],divisor))
    result=start_probe(pass,x,cfg,bc,solve,dir,budget,method;mid)
    if result.entry.status!=:resolved && x.theta==0.5
        # Only on terminal failure, diagnose the signed TR endpoint
        # on a private copy. Never pass this state to the integrator.
        offline=mkdir(joinpath(dir,"signed-$solve"))
        y,shift=shifted_stage(x,cfg)
        a=lw_probe(y,cfg,bc,solve,offline,budget,method)
        for k in 1:x.st.nz
            Experiment.append_row(joinpath(offline,"endpoints.csv"),
                (;k,old=x.old.E[3,k],shift=shift[k],U=a.st.E[3,k],
                  endpoint=a.st.E[3,k]-shift[k],a.entry.status))
        end
    end
    result
end

# Rebuild only the original run loop. Preserve the parent verification
# before recording the new solver and the explicit refinement factor.
source=read(driver,String)
@assert Experiment.digest(driver)=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde"
a=first(findfirst("function run_cloud(",source))
loop=source[a:last(findnext("\nend\n",source,a))]
@assert count("read_stream(",loop)==count("cap=Inf",loop)==1
Base.include_string(Main,replace(loop,"read_stream("=>"read_window(",
    "cap=Inf"=>"cap=step-first_step<divisor ? first_dt[]/divisor : Inf"),driver)
Base.invokelatest(run_cloud,ARGS[1:4]...,folder,128,true,stop_after,
                  joinpath(ARGS[5],"checkpoint-$(first_step-1)"))
