# One isolated proposal, testing the native predictor and compact
# preconditioner against the original stream. Never resume these data
# as part of the reference sequence.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use an isolated process")
length(ARGS)==7 || error("Expected TABLES RUN PIN SCHEDULE SERIES OUT STEP")
const folder=ARGS[6]
const count_lw=Ref(0)
driver=joinpath(@__DIR__,"cloud_ir_coupled.jl")
src=read(driver,String)
@assert bytes2hex(sha256(src))=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde"
body=first(split(src,"if ARGS==[\"--test\"]"))
resume="st,s,history=read_stream(resume,cfg,initial,contract)"
@assert count(resume,body)==1
Base.include_string(Main,replace(body,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh Julia process\")"=>"",
    resume=>"st,s,history=read_reference(resume,cfg,initial,contract)"),driver)
include("cloud_gas_rows.jl")
include("stream_lw_block.jl")
include("stream_lw_response.jl")

const NK=Titan.NewtonKrylov
const response=Ref{Union{Nothing,NK.AngularResponse}}(nothing)

# Check the parent under its own solver contract. The experimental
# output keeps every current solver digest and the exact parent digest.
function read_reference(path,cfg,initial,contract)
    base=deepcopy(contract)
    solver=base["solver"]
    for (name,digest) in (
        ("ActiveSet","1cfef50223687b4fdfdfc9eb099292ee5d865a8c8e4f2fcc29966d55cd1d8238"),
        ("GMRES","e57bea8c4a64eae64d7d915761609d9ce15819387f89326cc7ffa9d5466de3d2"),
        ("NewtonKrylov","a2e0c9d4702e22afa5bc983eeca52ca800cc3e832469c12299a7e31b69c984b7"),
        ("NewtonScaling","1d8811d54c97fed49b21dec771d794b8c747b608de27786e2b8852dd17da784a"))
        solver["src/solver/$name.jl"]=digest
    end
    pop!(solver,"src/solver/AngularPreconditioner.jl")
    digest=Experiment.digest(joinpath(path,"stream.h5"))
    state=read_stream(path,cfg,initial,base)
    @assert digest==Experiment.digest(joinpath(path,"stream.h5"))
    contract["trial"]=Dict("native_lw"=>true,"parent"=>digest)
    for name in (basename(@__FILE__),"cloud_gas_rows.jl","stream_lw_block.jl","stream_lw_response.jl")
        contract["methods"][name]=Experiment.digest(joinpath(@__DIR__,name))
    end
    state
end

function add_lw_angles!(J::Matrix{Float64},st,cfg,bc,w,coeff)
    local_rows=J[:,1:st.nz]
    invoke(add_lw_angles!,NTuple{6,Any},J,st,cfg,bc,w,coeff)
    response[]=NK.AngularResponse(3,J[:,1:st.nz]-local_rows)
    nothing
end

function solve_native!(st,old,nk,cfg,bc,L,dt,theta;u_grid_prescribed,allow_cross_stage_reuse,kwargs...)
    @assert L.ng==6 && cfg.radiation.edges_ev[2:3]==[11.2,13.58993546844375]
    solve=count_lw[]+=1
    mid=theta==1 ? copy(st) : nothing
    x=(;st,old,dt,theta,grid=u_grid_prescribed)
    method=Val(:response)
    limit=cfg.solver.newton_max_iter
    if !isnothing(mid)
        initial=lw_probe(x,cfg,bc,solve,mkdir(joinpath(folder,"initial-$solve")),limit,method)
        initial.entry.status==:resolved || error("Unresolved starting field")
        copyto!(st,initial.st)
    end
    gm=nk.gmres_total
    before=NK.material_predictor(3,st,old,nk,cfg,bc,L,dt,theta;u_grid_prescribed)
    isnothing(before.candidate) && error("No material candidate at solve $solve")
    copyto!(st,before.candidate)
    niters,ncauchy=before.niters,before.ncauchy
    Experiment.append_row(joinpath(folder,"material.csv"),
        (;step=st.step+1,solve,theta,dt,niters,ncauchy,gmres=nk.gmres_total-gm))
    for pass in 1:limit
        dir=pass==1 ? folder : mkdir(joinpath(folder,"repeat-$solve-$pass"))
        response[]=nothing
        candidate=lw_probe(x,cfg,bc,solve,dir,limit,method;mid)
        candidate.entry.status==:resolved || error("Unresolved correction")
        angular_response=something(response[])
        copyto!(st,candidate.st)
        gm=nk.gmres_total
        after=NK.newton_solve!(st,old,nk,cfg,bc,L,dt,theta;u_grid_prescribed,angular_response,kwargs...)
        niters+=after.niters
        ncauchy+=after.ncauchy
        after.converged || error("Full system rejected solve $solve")
        check=lw_probe(x,cfg,bc,solve,mkdir(joinpath(dir,"check-$solve")),0,method)
        Experiment.append_row(joinpath(folder,"verification.csv"),
            (;step=st.step+1,solve,theta,pass,before=before.niters,after=after.niters,
              after.trueres,after.dmax,gmres=nk.gmres_total-gm,check.entry.status))
        niters<=limit || error("Exceeded ordinary material budget at solve $solve")
        check.entry.status==:resolved && return (;after...,niters,ncauchy)
        mid=nothing
    end
    error("No joint convergence")
end

@assert BLAS.get_num_threads()==Threads.nthreads()==1
use_ray_rows!(ARGS[2])
file,stage=stage_source(ARGS[2])
key="result = newton_solve!("
@assert count(key,stage)==1
Base.include_string(Titan.Trbdf2,replace(stage,key=>"result = Main.solve_native!("),file)
k=parse(Int,ARGS[7])
@assert k>=length(readlines(ARGS[4]))
Base.invokelatest(run_cloud,ARGS[1:4]...,folder,128,true,k,joinpath(ARGS[5],"checkpoint-$(k-1)"))
