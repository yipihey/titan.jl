# One-process fault injection on two independent copies of a real
# checkpoint. No accepted state is saved or supplied to another step.
using Test
include("../scripts/cloud_retry_trace.jl")
include("../scripts/cloud_endpoint_trial.jl")

const guarded = Ref(false)
const injected = Ref(false)

function force_after_refresh(step)
    # Pin the known witness. The first endpoint solve accepted a shared
    # correction, the second used a new matrix after refreshing H₂.
    @assert !injected[] && solve_number[]==4 && accepted_cross[]
    @assert !cross_lift[] && !changed_rows[]
    injected[] = true
    !guarded[] || fallback_needed(step)
end

function inject(body)
    guard = "if !res2.converged && allow_csr && Main.fallback_needed(st_n.step+1)"
    count(guard,body)==1 || error("Unknown BDF fallback")
    # Exercise rejection AFTER a converged endpoint, with its populated
    # caches intact. A real first-attempt failure invalidates the test.
    replace(body,guard=>"@assert res2.converged && allow_csr\n                        if Main.force_after_refresh(st_n.step+1)")
end

function example(tables,root,pin,out)
    verify_cloud_inputs(root,pin,593,594)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    ref = archived_cloud_state(root,cfg,594)
    mkdir(out)
    function trial(use_guard)
        guarded[] = use_guard
        injected[] = false
        solve_number[] = 0
        dir = mkdir(joinpath(out,use_guard ? "guard" : "control"))
        tracefile[] = joinpath(dir,"iterations.csv")
        st = archived_cloud_state(root,cfg,593)
        L = Experiment.check_layout(st,cfg)
        nk = Titan.NewtonKrylov.NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines = H2Coupling(replay_tables(tables,root),st.nz)
        res = advance_step!(st,nk,cfg,bc,L;lines,target=2.840184e14)
        @test injected[] && res.ok && res.mode==:trbdf2 && solve_number[]>4
        @test st.step==594 && st.dt==ref.dt && st.time==ref.time && st.time_lo==ref.time_lo
        summary = (;solves=solve_number[],res.niters,res.err_est,gmres=nk.gmres_total,
                   lines.transfers,lines.reuses)
        println((;use_guard,summary...,same_as_original=isequal(st,ref)))
        flush(stdout)
        (;st,summary)
    end
    a = trial(false)
    b = trial(true)
    @test isequal(a.st,b.st)
    @test a.summary==b.summary
    @test readlines(joinpath(out,"guard","fallback.csv"))[2]=="594,4,true,false,false,true"
    verify_cloud_inputs(root,pin,593,594)
end

length(ARGS)==4 || error("Expected TABLES RUN PIN NEW_OUT")
observe_newton(ARGS[2],false,true;gravity=true,observe_exit=endpoint_newton)
observe_stages(ARGS[2];exits=true,transform=endpoint_stage)
install_endpoint_trial(ARGS[2];transform=inject)
@testset "Retain recovery across a line refresh" begin
    Base.invokelatest(example,ARGS...)
end
