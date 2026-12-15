# Compare the full-merit search with ordinary Newton at one cloud step.
# Always reset to the same native + angular checkpoint between trials.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Run in a fresh process")
const modes=if !isempty(ARGS) && startswith(first(ARGS),"--modes=")
    Tuple(Symbol.(split(split(popfirst!(ARGS),'=')[2],',')))
else
    (:control,:fixed,:free)
end
all(m->m in (:control,:fixed,:free,:held,:combined,:free_held,:free_combined),modes) &&
    allunique(modes) || error("Select distinct supported modes")
length(ARGS)>=7 || error("Expected TABLES RUN PIN SCHEDULE CONTROL OUT STEP...")
const try_project=Ref(false)
const check_decreases=true
const trial_mode=Ref(:control)
const trial_cap=Ref(Inf)
held_mode(m)=m in (:held,:combined,:free_held,:free_combined)
inner_active(st)=held_mode(trial_mode[])
const gas_mode=any(held_mode,modes) ? "--gas-exit" : ""

function mark_trial!(contract)
    for name in ("cloud_stream_projection.jl","cloud_krylov_projection.jl",
                 "cloud_projection_rescue.jl","cloud_newton_trace.jl","cloud_gas_rows.jl",
                 "cloud_held_gas.jl")
        contract["methods"][name]=Experiment.digest(joinpath(@__DIR__,name))
    end
    contract["trial"]=Dict("mode"=>string(trial_mode[]),"cap"=>trial_cap[])
end

# Retain the complete driver, including line transport, checks and ledger.
# Override only the duration cap and mark all output after reading the anchor.
driver=joinpath(@__DIR__,"cloud_ir_coupled.jl")
src=read(driver,String)
bytes2hex(sha256(src))=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde" ||
    error("Review transport and recording hooks")
body=first(split(src,"if ARGS==[\"--test\"]"))
Base.include_string(Main,replace(body,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh Julia process\")"=>"",
    "runtime[]=s"=>"mark_trial!(contract)\n    runtime[]=s",
    "cap=Inf"=>"cap=trial_cap[]"),driver)
include("cloud_krylov_projection.jl")
include("cloud_projection_rescue.jl")
include("cloud_gas_rows.jl")
include("cloud_held_gas.jl")

function observe_stage(st,sink,L,cfg,dt,theta,b,status,defect)
    dir=dirname(tracefile[])
    gas=stage_gas(st,sink,L,cfg,dt)
    inner_active(st) && !(gas.ratio<=cfg.solver.h2_coupling_tol) &&
        error("Gas defect changed after the exit check")
    Experiment.append_row(joinpath(dir,"stages.csv"),
        (;step=st.step+1,solve=solve_number[],dt,theta,status.converged,b.thermal,
          b.relative,b.newton,b.gmres,gas...))
    # H₂ losses enter the temperature row with positive sign. The
    # transferred field changes that row by the signed line defect.
    # Save all shells for an independent check of both maxima.
    gas.thermalized==0 || error("Separate combined rows before applying this thin-cloud audit")
    for i in 1:st.nz
        row=sink[:residual][(i-1)*L.neqn+L.it]
        scale=sink[:dm][i]*sink[:cs][i]^2
        Experiment.append_row(joinpath(dir,"gas.csv"),
            (;step=st.step+1,solve=solve_number[],zone=i,row,scale,change=defect[i]))
    end
end

function install_stages(root)
    file,body=stage_source(root)
    marker="status = _finish_ir!(status,st,old,sink,L,dt,θ)"
    count(marker,body)==1 || error("Unexpected IR closure")
    Base.include_string(Titan.Trbdf2,replace(body,marker=>marker*
        "\n            Main.observe_stage(st,sink,L,cfg,dt,θ,balance,status,defect)"),file)
end

function replay(lit,root,pin,schedule,control,out,k)
    k>length(readlines(schedule))-1 || error("Select an adaptive step")
    anchor=joinpath(control,"checkpoint-$(k-1)")
    reference=only(filter(s->startswith(s,"$k,"),readlines(joinpath(control,"steps.csv"))))
    folder=mkdir(joinpath(out,string(k)))
    for mode in modes
        dir=joinpath(folder,string(mode))
        tracefile[]=joinpath(dir,"search.csv")
        solve_number[]=0
        trial_mode[]=mode
        try_project[]=mode in (:fixed,:free,:combined,:free_combined)
        trial_cap[]=mode in (:free,:free_held,:free_combined) ? Inf : parse(Float64,split(reference,',')[4])
        run_cloud(lit,root,pin,schedule,dir,128,true,k,anchor)
        result=only(readlines(joinpath(dir,"steps.csv"))[2:end])
        if isfinite(trial_cap[]) && !held_mode(mode)
            split(result,',')[1:4]==split(reference,',')[1:4] || error("Unmatched clock")
        end
        if mode==:control
            @assert isequal(h5open(read,joinpath(dir,"step-$k.h5")),
                            h5open(read,joinpath(control,"step-$k.h5")))
        end
        println(mode," ",result)
        flush(stdout)
    end
end

BLAS.get_num_threads()==Threads.nthreads()==1 || error("Use one thread")
use_ray_rows!(ARGS[2])
install_probe(ARGS[2];rescue,modify=gas_hooks)
install_stages(ARGS[2])
mkdir(ARGS[6])
for k in parse.(Int,ARGS[7:end])
    Base.invokelatest(replay,ARGS[1:6]...,k)
end
