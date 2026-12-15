# Test a solver which contains the endpoint guard. First run the
# unmodified stepper, then exercise a private fault-injection copy.
using Test, Titan
using Titan.NewtonKrylov: NKWorkspace
using Titan.Trbdf2: advance_step!, H2Coupling
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("../scripts/verified_cloud.jl")
include("../scripts/replay_tables.jl")

const unconditional = Ref(false)

function forced_step()
    path = joinpath(pkgdir(Titan),"src","solver","Trbdf2.jl")
    src = read(path,String)
    sig = "function advance_step!("
    decision = "if !res2.converged && nk.endpoint_depends_on_band"
    count(sig,src)==count(decision,src)==1 || error("Unexpected solver version")
    start = first(findfirst(sig,src))
    body = src[start:last(findnext("\nend\n",src,start))]
    # Only the first (otherwise successful) BDF endpoint is exercised.
    # Require use of the saved band even after the second line refresh.
    patched = replace(body,sig=>"function forced_step!(",
        decision=>"""@assert res2.converged && allow_csr && st_n.step==593
                        if Main.unconditional[] || nk.endpoint_depends_on_band""")
    Base.include_string(Titan.Trbdf2,patched,path)
end

function exercise(stepper,tables,root,pin;injected=false)
    verify_cloud_inputs(root,pin,593,595)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    st = archived_cloud_state(root,cfg,593)
    L = Experiment.check_layout(st,cfg)
    nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(replay_tables(tables,root),st.nz)
    for k in 594:(injected ? 594 : 595)
        ref = archived_cloud_state(root,cfg,k)
        res = stepper(st,nk,cfg,bc,L;lines,target=2.840184e14)
        work = (nk.gmres_total,lines.transfers,lines.reuses)
        @test res.ok && res.mode==:trbdf2 && st.step==k
        @test (st.time,st.time_lo,st.dt)==(ref.time,ref.time_lo,ref.dt)
        if injected
            @test res.niters==18 && work==(145,9,0)
        else
            @test isequal(st,ref)
            @test work==(k==594 ? (98,6,0) : (321,17,1))
        end
        @test nk.endpoint_depends_on_band
        println((;k,injected,unconditional=unconditional[],work,res.niters,res.err_est,exact=isequal(st,ref)))
        flush(stdout)
    end
    verify_cloud_inputs(root,pin,593,595)
    st
end

length(ARGS)==3 || error("Expected TABLES RUN PIN")
@testset "Unmodified guarded stepper with Run 63 inputs" begin
    exercise(advance_step!,ARGS...)
end
@testset "Recovery after a later H₂ refresh" begin
    stepper = forced_step()
    unconditional[] = true
    control = Base.invokelatest(exercise,stepper,ARGS...;injected=true)
    unconditional[] = false
    trial = Base.invokelatest(exercise,stepper,ARGS...;injected=true)
    @test isequal(trial,control)
end
