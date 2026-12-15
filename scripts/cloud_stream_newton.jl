# Observe each Newton solve, including failed stages, on exact replays
# of a single Run 66 step. No diagnostic checkpoint leaves the temp dir.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Run in a fresh process")
const trace_lw=!isempty(ARGS) && first(ARGS)=="--lw"
trace_lw && popfirst!(ARGS)
length(ARGS)>=7 || error("Expected [--lw] TABLES RUN PIN SCHEDULE CONTROL OUT STEP...")
driver=joinpath(@__DIR__,"cloud_ir_coupled.jl")
src=read(driver,String)
bytes2hex(sha256(src))=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde" ||
    error("Review transport and recording hooks")
body=first(split(src,"if ARGS==[\"--test\"]"))
Base.include_string(Main,replace(body,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh Julia process\")"=>""),driver)
include("cloud_retry_trace.jl")
trace_lw && include("stream_lw_stage.jl")

function observe_ir(st,status,dt,theta,shared)
    Experiment.append_row(joinpath(dirname(tracefile[]),"angular.csv"),
        (;step=st.step+1,solve=solve_number[],dt,theta,shared,status.converged))
end

function finish_observer(body)
    marker="status = _finish_ir!(status,st,old,sink,L,dt,θ)"
    count(marker,body)==1 || error("Unexpected IR closure")
    capture=trace_lw ? "Main.capture_lw(st,sink,L,cfg,dt,θ,coupled,u_grid_prescribed)\n            " : ""
    replace(body,marker=>capture*marker*"\n            Main.observe_ir(st,status,dt,θ,allow_cross_stage_reuse)")
end

function replay_newton(lit,root,pin,schedule,control,out,k)
    tracefile[]=joinpath(mkdir(joinpath(out,string(k))),"newton.csv")
    solve_number[]=0
    bundle=joinpath(control,"checkpoint-$(k-1)")
    mktempdir() do tmp
        dir=joinpath(tmp,"trial")
        run_cloud(lit,root,pin,schedule,dir,128,true,k,bundle)
        expected=only(filter(s->startswith(s,"$k,"),readlines(joinpath(control,"steps.csv"))))
        @assert only(readlines(joinpath(dir,"steps.csv"))[2:end])==expected
        @assert isequal(h5open(read,joinpath(dir,"step-$k.h5")),
                        h5open(read,joinpath(control,"step-$k.h5")))
        contract=stream_contract(root,pin,schedule,128,true)
        _,cfg,_=Experiment.restore(root;exact_runtime=true)
        initial=archived_cloud_state(root,cfg,0)
        endpoint(path)=read_stream(joinpath(path,"checkpoint-$k"),cfg,initial,contract)
        a,s,_=endpoint(dir)
        b,t,_=endpoint(control)
        @assert isequal(a,b) && angular_digest(s.old)==angular_digest(t.old)
        Experiment.append_row(joinpath(out,"verified.csv"),(;step=k,solves=solve_number[],
            angular=angular_digest(s.old),checkpoint=Experiment.digest(joinpath(control,"checkpoint-$k","stream.h5"))))
    end
end

use_ray_rows!(ARGS[2])
observe_newton(ARGS[2],false,true;gravity=true,observe_exit=trace_lw ? lw_exits : identity)
observe_stages(ARGS[2];transform=finish_observer)
mkdir(ARGS[6])
for k in parse.(Int,ARGS[7:end])
    Base.invokelatest(replay_newton,ARGS[1:6]...,k)
end
