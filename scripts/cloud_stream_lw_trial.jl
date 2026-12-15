# Single-proposal research test. No result enters a reference continuation.
# The second full Newton solve owns the candidate. A failed radiation check
# aborts this experiment before H₂ closure and before publishing a step.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh process")
const repeat_lw=!isempty(ARGS) && first(ARGS)=="--iterate"
repeat_lw && popfirst!(ARGS)
length(ARGS)==7 || error("Expected [--iterate] TABLES RUN PIN SCHEDULE SERIES OUT STEP")
driver=joinpath(@__DIR__,"cloud_ir_coupled.jl")
src=read(driver,String)
bytes2hex(sha256(src))=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde" ||
    error("Review transport hooks")
body=first(split(src,"if ARGS==[\"--test\"]"))
resume="st,s,history=read_stream(resume,cfg,initial,contract)"
count(resume,body)==1 || error("Unexpected restart")
Base.include_string(Main,replace(body,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh Julia process\")"=>"",
    resume=>resume*"\n        mark_lw!(contract)"),driver)
include("cloud_gas_rows.jl")
include("stream_lw_block.jl")
include("stream_lw_response.jl")

const count_lw=Ref(0)
const folder=ARGS[6]

function mark_lw!(contract)
    contract["trial"]=Dict("iterate"=>repeat_lw)
    for name in ("cloud_stream_lw_trial.jl","cloud_gas_rows.jl","stream_lw_block.jl","stream_lw_response.jl")
        contract["methods"][name]=Experiment.digest(joinpath(@__DIR__,name))
    end
end

function refine_lw!(st,old,nk,cfg,bc,L,dt,theta;u_grid_prescribed,allow_cross_stage_reuse,kwargs...)
    seed=theta==1 ? copy(st) : nothing
    solve=count_lw[]+=1
    newton=Titan.NewtonKrylov.newton_solve!
    before=newton(st,old,nk,cfg,bc,L,dt,theta;u_grid_prescribed,allow_cross_stage_reuse,kwargs...)
    before.converged || error("Initial material solve failed")
    x=(;st,old,dt,theta,grid=u_grid_prescribed)
    niters,ncauchy=before.niters,before.ncauchy
    method=repeat_lw ? Val(:response) : false
    # Alternate the two solves only while the ordinary material
    # iteration budget remains. Always give the full system last say.
    for pass in 1:cfg.solver.newton_max_iter
        dir=pass==1 ? folder : mkdir(joinpath(folder,"repeat-$solve-$pass"))
        elapsed=@timed lw_probe(x,cfg,bc,solve,dir,8,method;mid=seed)
        candidate=elapsed.value
        candidate.entry.status==:resolved || error("No positive LW correction at solve $solve")
        copyto!(st,candidate.st)
        after=newton(st,old,nk,cfg,bc,L,dt,theta;u_grid_prescribed,allow_cross_stage_reuse=false,kwargs...)
        niters+=after.niters
        ncauchy+=after.ncauchy
        after.converged || error("Full system rejected the candidate")
        check=lw_probe(x,cfg,bc,solve,mkdir(joinpath(dir,"check-$solve")),0,method)
        Experiment.append_row(joinpath(folder,"verification.csv"),
            (;step=st.step+1,solve,theta,before=before.niters,after=after.niters,after.trueres,
              after.dmax,elapsed.time,elapsed.bytes,check.entry.status))
        niters<=cfg.solver.newton_max_iter || error("Exceeded ordinary material budget")
        check.entry.status==:resolved && return (;after...,niters,ncauchy)
        repeat_lw || error("Full system moved off the LW solution")
        seed=nothing
    end
    error("No joint convergence")
end

function insert_lw(root)
    file,stage=stage_source(root)
    key="result = newton_solve!("
    count(key,stage)==1 || error("Unexpected material call")
    Base.include_string(Titan.Trbdf2,replace(stage,key=>"result = Main.refine_lw!("),file)
end

BLAS.get_num_threads()==Threads.nthreads()==1 || error("Use one thread")
use_ray_rows!(ARGS[2])
insert_lw(ARGS[2])
k=parse(Int,ARGS[7])
k>=length(readlines(ARGS[4])) || error("Expected an adaptive step")
Base.invokelatest(run_cloud,ARGS[1:4]...,folder,128,true,k,joinpath(ARGS[5],"checkpoint-$(k-1)"))
