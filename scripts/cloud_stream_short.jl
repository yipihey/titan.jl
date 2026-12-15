# Whole-step comparison with an unmodified control in another process.
# Check native and angular data at every step. Keep both trials separate.
using SHA, LinearAlgebra
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh process")
length(ARGS)==9 || error("Expected direct|short TABLES RUN PIN SCHEDULE SERIES OUT PARENT STOP")
const variant=popfirst!(ARGS)
@assert variant in ("direct","short")
const driver=joinpath(@__DIR__,"cloud_ir_coupled.jl")
src=read(driver,String)
@assert bytes2hex(sha256(src))=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde"
body=first(split(src,"if ARGS==[\"--test\"]"))
resume="st,s,history=read_stream(resume,cfg,initial,contract)"
module_file="include(\"ir_characteristics.jl\")"
@assert count(resume,body)==count(module_file,body)==1
const sources=Dict(name=>bytes2hex(sha256(read(joinpath(@__DIR__,name)))) for name in
                   ("cloud_stream_short.jl","ir_thin_polynomials.jl"))
function trial_contract(base)
    c=deepcopy(base)
    merge!(c["methods"],sources)
    c["trial"]=Dict("polynomial"=>variant)
    c
end
# Read the parent under the original contract and require exact
# reconstruction. Mark all newly written bundles with the trial variant.
Base.include_string(Main,replace(body,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh Julia process\")"=>"",
    module_file=>(variant=="short" ?
        "include(\"ir_thin_polynomials.jl\")\nconst Characteristics=ShortRays.Characteristics" : module_file),
    resume=>resume*"\n        contract=trial_contract(contract)"),driver)

function benchmark(lit,root,pin,schedule,series,out,parent,stop)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && 1<parent<stop
    @assert !ispath(out)
    mkdir(out)
    base=stream_contract(root,pin,schedule,128,true)
    test=trial_contract(base)
    _,cfg,_=Experiment.restore(root;exact_runtime=true)
    initial=archived_cloud_state(root,cfg,0)
    bundle(dir,k)=joinpath(dir,"checkpoint-$k")
    rows=readlines(joinpath(series,"steps.csv"))
    for (label,start,last) in (("warm",parent,parent),("timed",parent+1,stop))
        folder=joinpath(out,label)
        run_cloud(lit,root,pin,schedule,folder,128,true,last,bundle(series,start-1))
        @assert readlines(joinpath(folder,"steps.csv"))[2:end]==rows[start+1:last+1]
        for k in start:last
            profile(dir)=h5open(read,joinpath(dir,"step-$k.h5"))
            @assert isequal(profile(series),profile(folder))
            a,s,slabs=read_stream(bundle(folder,k),cfg,initial,test)
            b,t,reference=read_stream(bundle(series,k),cfg,initial,base)
            @assert isequal(a,b) && angular_digest(s.old)==angular_digest(t.old)
            @assert length(slabs)==length(reference)
            @assert all(isequal(getfield(x,f),getfield(y,f)) for (x,y) in zip(slabs,reference)
                        for f in fieldnames(LightSlab))
            Experiment.append_row(joinpath(out,"verified.csv"),
                (;step=k,variant,angular=angular_digest(s.old),driver=sources["cloud_stream_short.jl"],
                  polynomial=sources["ir_thin_polynomials.jl"]))
        end
    end
    @assert all(Experiment.digest(joinpath(@__DIR__,name))==hash for (name,hash) in sources)
end

use_ray_rows!(ARGS[2])
Base.invokelatest(benchmark,ARGS[1:6]...,parse.(Int,ARGS[7:8])...)
