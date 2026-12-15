# Reassemble all five preconditioner bands at archived Run 66
# Newton states. Use separate processes to compare compiled paths.
using SHA, Serialization, LinearAlgebra
length(ARGS)>=7 || error("Expected TABLES RUN PIN TRACE OUT direct|reuse STEPS...")
const reuse_ir=ARGS[6]=="reuse"
@assert reuse_ir || ARGS[6]=="direct"
include("../scripts/lw_diagnostic_setup.jl")
if reuse_ir
    include("../scripts/ir_trial_reuse.jl")
    include("test_ir_trial_reuse.jl")
    include("test_ir_coupled.jl")
end

function assemble(x,cfg,bc,nk,L,sc)
    Titan.NewtonKrylov.assemble_band!(nk,x.st,x.old,sc,cfg,bc,L,x.dt,x.theta;
                                     u_grid_prescribed=x.grid,precond_only=cfg.solver.use_krylov)
end

function band_hash(nk)
    hash=SHA.SHA2_256_CTX()
    for field in (nk.R0,nk.Fjmax,nk.E...)
        @assert all(isfinite,field)
        SHA.update!(hash,reinterpret(UInt8,vec(field)))
    end
    bytes2hex(SHA.digest!(hash))
end

function measure(x,cfg,bc,solve,out)
    L=Experiment.check_layout(x.st,cfg)
    sc=compute_scales(x.st,cfg;dt=x.dt)
    nk=NKWorkspace(L.neqn,x.st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    s=replay_rays(x)
    assemble(x,cfg,bc,nk,L,sc)
    digest=band_hash(nk)
    # Make only the first colour cold on each measurement. Keep the
    # same angular preparation and storage on both paths.
    for sample in 1:5
        reuse_ir && (s.scratch[IRTrialMemo].source=nothing)
        first=s.calls
        previous=reuse_ir ? s.scratch[IRTrialMemo].hits : 0
        result=@timed assemble(x,cfg,bc,nk,L,sc)
        calls=s.calls-first
        hits=reuse_ir ? s.scratch[IRTrialMemo].hits-previous : 0
        @assert 0<=hits<calls && band_hash(nk)==digest
        Experiment.append_row(out,(;step=x.st.step+1,solve,x.theta,sample,calls,hits,
                                    result.time,result.bytes,digest))
    end
end

function benchmark_bands(lit,root,pin,trace,out,steps)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && !ispath(out)
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    for k in steps
        dir=joinpath(trace,string(k))
        for row in readlines(joinpath(dir,"angular.csv"))[end-1:end]
            solve=parse(Int,split(row,',')[2])
            x=deserialize(joinpath(dir,"stage-$solve.jls"))
            @assert x.st.step+1==k && last(split(row,','))=="true"
            measure(x,cfg,bc,solve,out)
        end
    end
    verify_cloud_inputs(root,pin,0,23)
end

use_ray_rows!(ARGS[2])
Base.invokelatest(benchmark_bands,ARGS[1:5]...,parse.(Int,ARGS[7:end]))
