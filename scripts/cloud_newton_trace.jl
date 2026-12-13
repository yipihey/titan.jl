# Offline probe for the transient red cloud. Use the recorded solver project
# in a fresh process. Only the in-memory copy of Newton gets logging.
# Reproduce a known neighbour exactly before interpreting the next proposal.
# Optional --strict-cauchy tests requiring actual decrease in the fallback
# line search. Only compare against accepted states. Never write a restart.
using Titan, TOML
using Titan.Trbdf2: H2Coupling, advance_step!
include(joinpath(dirname(Base.active_project()),"scripts","experiment.jl"))
include("replay_tables.jl")
include("verified_cloud.jl")

const tracefile = Ref("")
const solve_number = Ref(0)

function observe_rows(st,nk,L,it,dt,θ,merit,weights,trueres,used_reuse)
    peak,i = findmax(eachindex(nk.R0)) do k
        a = abs(nk.R0[k])
        (merit[k]>0 ? a/merit[k] : a)*weights[k]
    end
    peak==trueres || error("Inconsistent residual measurement")
    node = cld(i,L.neqn)
    row = mod1(i,L.neqn)
    Experiment.append_row(tracefile[],(;step=st.step+1,solve=solve_number[],dt,theta=θ,
        iteration=it,reuse=Int(used_reuse),gmres_total=nk.gmres_total,
        node,row,peak,unscaled=nk.R0[i],scale=merit[i],weight=weights[i],
        masked=Int(nk.floor_mask[i]),centre_K=st.T[1],second_K=st.T[2],w=st.w[node]))
    nothing
end

function observe_cauchy(st,trial,nk,it,α,tc,slope,before,after,strict)
    predicted = -1e-4 * α * tc * slope
    previous = 0.5 * before^2
    armijo = isfinite(after) && 0.5 * after^2 <= previous - predicted
    Experiment.append_row(joinpath(dirname(tracefile[]),"cauchy.csv"),
        (;step=st.step+1,solve=solve_number[],iteration=it,alpha=α,before,after,
          predicted,spacing=eps(previous),armijo,strict,
          same_state=isequal(st,trial),same_residual=isfinite(after) && isequal(nk.R0,nk.R_try)))
    nothing
end

function observe_newton(root,strict)
    path = "src/solver/NewtonKrylov.jl"
    file = joinpath(pkgdir(Titan),path)
    Experiment.digest(file)==Experiment.digest(joinpath(root,"source",path))==
        "3a987f951d67f656b17d4dee1de6ae69c6160fe6670a424b0f691d7458520d6d" ||
        error("Expected the Run 55 Newton solver")
    src = read(file,String)
    start = first(findfirst("function newton_solve!",src))
    body = src[start:last(findnext("\nend\n",src,start))]
    entry = "tol    = cfg.solver.newton_tol"
    where_peak = "ω_mer = nk.ωm"
    armijo = "if isfinite(merit1) && 0.5 * merit1^2 <= Psi0 + 1e-4 * α * tc * slope"
    count(entry,body)==count(where_peak,body)==count(armijo,body)==1 || error("Unexpected Newton code")
    body = replace(body,entry=>"Main.solve_number[] += 1\n    "*entry,
        armijo=>"Main.observe_cauchy(st,st_try,nk,it,α,tc,slope,merit0,merit1,$strict)\n                    "*
                armijo*(strict ? " && merit1 < merit0" : ""),
        where_peak=>"Main.observe_rows(st,nk,L,it,dt,θ,row_mer,w_row,trueres,used_reuse)\n            "*where_peak)
    Base.include_string(Titan.NewtonKrylov,body,file)
end

function trace_step(tables,root,manifest,out,anchor,target,strict)
    pinned_end = strict ? anchor+1 : anchor
    verify_cloud_inputs(root,manifest,anchor-1,pinned_end)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    function restore(k)
        s,c = load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",k)))
        c==cfg && s.step==k || error("Checkpoint or configuration mismatch")
        s
    end
    st = restore(anchor-1)
    L = Experiment.check_layout(st,cfg)
    nk = Titan.NewtonKrylov.NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(replay_tables(tables,root),st.nz)
    tracefile[] = joinpath(mkdir(out),"iterations.csv")
    println("layout ",L)
    for k in anchor:anchor+1
        previous = copy(st)
        res = advance_step!(st,nk,cfg,bc,L;lines,target)
        println((;k,res.ok,res.mode,res.dt_used,res.niters,res.err_est,
                 transfers=lines.transfers,reuse=lines.reuses,gmres=nk.gmres_total))
        flush(stdout)
        if !res.ok
            k>pinned_end || error("Pinned step failed")
            all(f->f===:ctrl || isequal(getfield(previous,f),getfield(st,f)),fieldnames(typeof(st))) ||
                error("Rollback changed the physical state")
            break
        end
        committed = TOML.parsefile(joinpath(root,"latest.toml"))["step"]
        if committed>=k
            isequal(st,restore(k)) || error("Replay differs at step $k")
            println("Exactly reproduced step $k")
        else
            k>pinned_end || error("Missing pinned checkpoint")
            save_checkpoint(joinpath(out,"trial.h5"),st,cfg)
            println("Trial only. No archived endpoint is available yet.")
        end
        flush(stdout)
    end
    verify_cloud_inputs(root,manifest,anchor-1,pinned_end)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    strict = !isempty(ARGS) && first(ARGS)=="--strict-cauchy"
    strict && popfirst!(ARGS)
    length(ARGS)==6 || error("Expected [--strict-cauchy] TABLES RUN PIN OUTPUT ANCHOR TARGET_S")
    observe_newton(ARGS[2],strict)
    Base.invokelatest(trace_step,ARGS[1:4]...,parse(Int,ARGS[5]),parse(Float64,ARGS[6]),strict)
end
