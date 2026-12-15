# Test whether enforcing the LW equations from before the first bad
# central flux preserves positivity at later times. One process per arm.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use an isolated process")
length(ARGS)==9 || error("Expected TABLES RUN PIN SCHEDULE PARENT OUT FIRST TARGET STEPS.csv")
const target_file=pop!(ARGS)
const target_digest=bytes2hex(sha256(read(target_file)))
const goal=let k=last(ARGS)
    row=only(filter(r->startswith(r,k*","),readlines(target_file)))
    Tuple(parse.(Float64,split(row,',')[2:3]))
end

# Earlier isolated single-proposal tests aborted on a failed ordinary
# material solve. Return its complete failure status to the normal
# controller instead. Keep every later radiation and full-system gate.
function allow_material_retry(pre)
    marker="before.converged || error(\"Initial material solve failed\")"
    @assert count(marker,pre)==1
    replace(pre,marker=>"""
    if !before.converged
        Experiment.append_row(joinpath(folder,"rejections.csv"),
            (;step=st.step+1,solve,theta,dt,before.niters,before.dmax,before.trueres))
        return before
    end""")
end

predictor=joinpath(@__DIR__,"cloud_lw_predict.jl")
@assert bytes2hex(sha256(read(predictor)))=="e8928f0ead98501a303838103fa83b08393c429c3823f4fd6ad28b4d271349c2"
prefix=first(split(read(predictor,String),"Base.invokelatest(run_cloud,"))
install="Base.include_string(Main,replace(setup,"
@assert count(install,prefix)==1
Base.include_string(Main,replace(prefix,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use an isolated process\")"=>"",
    "push!(ARGS,\"matched\")"=>"push!(ARGS,\"original\")",
    install=>"setup=replace(setup,hook=>\"pre=allow_material_retry(pre)\\n\"*hook)\n"*install,
    "elapsed=@timed start_probe("=>"elapsed=@timed choose_probe("),predictor)
include("stream_lw_midpoint.jl")

function choose_probe(pass,x,cfg,bc,solve,dir,budget,method;mid)
    ordinary=lw_probe(x,cfg,bc,solve,dir,budget,method;mid)
    fallback=ordinary.entry.status!=:resolved
    result=fallback ? start_probe(1,x,cfg,bc,solve,mkdir(joinpath(dir,"guess-$solve")),
                                  budget,method;mid) : ordinary
    Experiment.append_row(joinpath(folder,"choices.csv"),
        (;step=x.st.step+1,solve,pass,x.theta,x.dt,ordinary=ordinary.entry.status,
          first_updates=ordinary.entry.iter,fallback,
          extra_updates=fallback ? result.entry.iter : 0,result.entry.status))
    if result.entry.status!=:resolved && x.theta==0.5
        # Offline interpretation of the failed direction only.
        y,shift=shifted_stage(x,cfg)
        log=mkdir(joinpath(dir,"signed-$solve"))
        signed=lw_probe(y,cfg,bc,solve,log,budget,method)
        for k in 1:x.st.nz
            Experiment.append_row(joinpath(log,"endpoints.csv"),
                (;k,old=x.old.E[3,k],shift=shift[k],U=signed.st.E[3,k],
                  endpoint=signed.st.E[3,k]-shift[k],signed.entry.status))
        end
    end
    result
end

function resume_chain(path,cfg,initial,contract)
    mark_lw!(contract)
    for name in ("cloud_lw_window.jl","cloud_lw_retry.jl","stream_lw_midpoint.jl")
        contract["methods"][name]=Experiment.digest(joinpath(@__DIR__,name))
    end
    contract["trial"]["divisor"]=1
    if first_step>74
        identify_chain!(contract)
    end
    saved=read_stream(path,cfg,initial,contract)
    @assert saved[1].step==first_step-1 && _clock(saved[1])<goal
    first_step==74 && identify_chain!(contract)
    saved
end

function identify_chain!(contract)
    contract["methods"][basename(@__FILE__)]=Experiment.digest(@__FILE__)
    merge!(contract["trial"],Dict("target"=>stop_after,"steps"=>target_digest))
end

@assert first_step>=74
source=read(driver,String)
@assert Experiment.digest(driver)=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde"
a=first(findfirst("function run_cloud(",source))
body_loop=source[a:last(findnext("\nend\n",source,a))]
loop_marker="for step in st.step+1:last_step"
@assert count("read_stream(",body_loop)==count("cap=Inf",body_loop)==count(loop_marker,body_loop)==1
Base.include_string(Main,replace(body_loop,
    "read_stream("=>"resume_chain(",
    loop_marker=>"while _clock(st)<goal\n        step=st.step+1",
    "cap=Inf"=>"cap=refinement_cap(_clock(st),goal,st.dt_next,cfg.solver.dt_min,true)",
    "r.ok &&"=>"_clock(before)<_clock(st)<=goal && r.ok &&"),driver)
Base.invokelatest(run_cloud,ARGS[1:4]...,folder,128,true,stop_after,
                  joinpath(ARGS[5],"checkpoint-$(first_step-1)"))
@assert bytes2hex(sha256(read(target_file)))==target_digest
