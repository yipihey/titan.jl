# Offline probe for the transient clouds. Use the recorded solver project
# in a fresh process. Only the in-memory copy of Newton gets logging.
# Reproduce a known neighbour exactly before interpreting the next proposal.
# Optional --strict-cauchy tests requiring actual decrease in the fallback
# line search. Only compare against accepted states. Never write a restart.
# --published-pair traces the already strict Run 56 solver unchanged,
# including GMRES calls and Newton line trials. Both accepted states must
# reproduce exactly. A nonfinite returned merit may indicate rejection
# before residual evaluation. Never read stale residuals in that case.
using Titan, TOML
using Titan.Trbdf2: H2Coupling, advance_step!
# The streaming driver loads these same interfaces before installing
# observers. Replacing its Experiment module would invalidate its types.
isdefined(@__MODULE__, :Experiment) ||
    include(joinpath(dirname(Base.active_project()),"scripts","experiment.jl"))
isdefined(@__MODULE__, :replay_tables) || include("replay_tables.jl")
isdefined(@__MODULE__, :verify_cloud_inputs) || include("verified_cloud.jl")

const tracefile = Ref("")
const solve_number = Ref(0)
const include_masked_rows = Ref(false)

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

function observe_linear(st,it,nk,gres,target,reuse,kind)
    Experiment.append_row(joinpath(dirname(tracefile[]),"linear.csv"),
        (;step=st.step+1,solve=solve_number[],iteration=it,kind,reuse,
          masked=count(nk.floor_mask),gmres_total=nk.gmres_total,
          gres.iters,gres.ok,gres.relres,target,met=gres.ok && gres.relres<=target))
    nothing
end

function observe_trial(st,nk,it,trial,α,before,after,threshold,mer,weight,kind)
    # Compare each measured residual with ideal Newton contraction at
    # the actual damping. This is a discrepancy, not a derivative test.
    valid = isfinite(after)
    mask2 = active2 = difference2 = 0.0
    peak = idx = 0
    base = actual = 0.0
    if valid
        for i in eachindex(nk.R0)
            scale = mer[i] > 0 ? mer[i] : 1.
            r0 = weight[i]*(nk.R0[i]/scale)
            r1 = weight[i]*(nk.R_try[i]/scale)
            if nk.floor_mask[i]
                mask2 += r1*r1
            else
                active2 += r1*r1
            end
            gap = r1 - (1-α)*r0
            difference2 += gap*gap
            if idx == 0 || abs(gap) > peak
                peak,idx,base,actual = abs(gap),i,r0,r1
            end
        end
    end
    _,j = findmax(abs,nk.gdir)
    Experiment.append_row(joinpath(dirname(tracefile[]),"trials.csv"),
        (;step=st.step+1,solve=solve_number[],iteration=it,kind,trial,alpha=α,
          before,after,threshold,masked=valid ? sqrt(mask2) : missing,
          unmasked=valid ? sqrt(active2) : missing,gap=valid ? sqrt(difference2) : missing,
          node=valid ? cld(idx,nk.neqn) : missing,row=valid ? mod1(idx,nk.neqn) : missing,
          at_mask=valid ? nk.floor_mask[idx] : missing,
          initial=valid ? base : missing,measured=valid ? actual : missing,
          raw_node=cld(j,nk.neqn),raw_row=mod1(j,nk.neqn),raw_step=nk.gdir[j],
          applied_step=α*nk.δ[j],raw_weight=weight[j]))
    nothing
end

function linear_observers(body; experiment=false)
    # The three call sites solve the initial system, the augmented mask
    # and the active-set fallback respectively. Log after each return.
    kinds = (:initial,:augmented,:fallback)
    starts = findall("gres = gmres_solve!",body)
    length(starts)==length(kinds) || error("Unexpected GMRES call sites")
    for (kind,site) in reverse(collect(zip(kinds,starts)))
        stop = last(findnext("u_grid_prescribed, eos_nuc_pre)",body,last(site)))
        call = "Main.observe_linear(st,it,nk,gres,rtol_gm_eff,used_reuse,:$kind)"
        body = body[1:stop]*"\n"*call*body[nextind(body,stop):end]
        if experiment && kind == :augmented
            which = "(Main.include_masked_rows[] ? gmres_full_rows! : gmres_solve!)"
            body = body[1:first(site)-1]*"gres = "*which*body[nextind(body,last(site)):end]
        end
    end
    marker = "merit_last = merit1"
    trials = findall(marker,body)
    length(trials)==2 || error("Unexpected line search sites")
    for (kind,site) in reverse(collect(zip((:newton,:fallback),trials)))
        call = "Main.observe_trial(st,nk,it,tr_ls,α,merit0,merit1,ls_thr,row_mer,w_row,:$kind)"
        body = body[1:last(site)]*"\n"*call*body[nextind(body,last(site)):end]
    end
    body
end

function observe_newton(root,strict,published; experiment=false,gravity=false,observe_exit=identity)
    path = "src/solver/NewtonKrylov.jl"
    file = joinpath(pkgdir(Titan),path)
    expected = published ? "a2e9aec31e5c1e65b390e36818f831e0a4314c5ec0bc4628e7d27340d01f7605" :
        "3a987f951d67f656b17d4dee1de6ae69c6160fe6670a424b0f691d7458520d6d"
    if gravity
        published && !strict && !experiment || error("Use observation only for Run 60")
        expected = "a2e0c9d4702e22afa5bc983eeca52ca800cc3e832469c12299a7e31b69c984b7"
    end
    Experiment.digest(file)==Experiment.digest(joinpath(root,"source",path))==expected ||
        error("Expected the archived Run $(gravity ? 60 : published ? 56 : 55) Newton solver")
    src = read(file,String)
    start = first(findfirst("function newton_solve!",src))
    body = src[start:last(findnext("\nend\n",src,start))]
    entry = "tol    = cfg.solver.newton_tol"
    where_peak = "ω_mer = nk.ωm"
    armijo = published ? "if _cauchy_decreases(merit0,merit1,-1e-4 * α * tc * slope)" :
        "if isfinite(merit1) && 0.5 * merit1^2 <= Psi0 + 1e-4 * α * tc * slope"
    published && (body = linear_observers(body;experiment))
    count(entry,body)==count(where_peak,body)==count(armijo,body)==1 || error("Unexpected Newton code")
    body = replace(body,entry=>"Main.solve_number[] += 1\n    "*entry,
        armijo=>"Main.observe_cauchy(st,st_try,nk,it,α,tc,slope,merit0,merit1,$(strict || published))\n                    "*
                armijo*(strict ? " && merit1 < merit0" : ""),
        where_peak=>"Main.observe_rows(st,nk,L,it,dt,θ,row_mer,w_row,trueres,used_reuse)\n            "*where_peak)
    Base.include_string(Titan.NewtonKrylov,observe_exit(body),file)
end

function trace_step(tables,root,manifest,out,anchor,target,pair)
    pinned_end = pair ? anchor+1 : anchor
    verify_cloud_inputs(root,manifest,anchor-1,pinned_end)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    st = archived_cloud_state(root,cfg,anchor-1)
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
            isequal(st,archived_cloud_state(root,cfg,k)) || error("Replay differs at step $k")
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
    published = !isempty(ARGS) && first(ARGS)=="--published-pair"
    (strict || published) && popfirst!(ARGS)
    length(ARGS)==6 || error("Expected [--strict-cauchy | --published-pair] TABLES RUN PIN OUTPUT ANCHOR TARGET_S")
    observe_newton(ARGS[2],strict,published)
    Base.invokelatest(trace_step,ARGS[1:4]...,parse(Int,ARGS[5]),parse(Float64,ARGS[6]),strict || published)
end
