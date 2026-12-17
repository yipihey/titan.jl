# Single Newton solve only. A paired direction cannot accept convergence.
include("native_cloud_lw.jl")
struct EndSolve <: Exception end
const pairs = NamedTuple[]
const result = NamedTuple[]
function stop_at_result(r)
    push!(result,r)
    throw(EndSolve())
end

function paired_search(body)
    marker = "α *= 0.5"
    search = """
    if tr_ls==1 && !used_reuse && any(nk.floor_mask[10:L.neqn:end])
        # Original Newton direction was rejected. Leave its merit test intact.
        # The next ordinary trial restores nk.gdir if this one fails.
        for j in 1:(st.nz+1)
            nk.δ[(j-1)*L.neqn + 10] = 0.
            nk.δ[(j-1)*L.neqn + 11] = 0.
        end
        alternate = _trial_merit!(st_try, st, nk, δ_zero, sc_it, old, cfg, bc, L, dt, θ,
                                  α, underflow_guard, u_grid_prescribed, tpre_it, row_mer, w_row)
        push!(Main.pairs,(;it,α,merit0,merit1,alternate,ls_thr))
        if alternate<=ls_thr
            dmax_acc, _, dmax_qs_acc = _measure_step_dmax(st, nk.δ, w_row, L, trace_x_weight, α, sc_it; θdt=θ*dt)
            Main.observe(st,st_try,nk,L,cfg,dt,θ,it,w_row,row_mer,trace_x_weight,α,sc_it,dmax_acc)
            copyto!(st, st_try)
            accepted = true
            paired = true
            α_acc = α
            merit1_acc = alternate
            break
        end
    end
    """
    @assert findfirst("merit_last = merit1",body).start < findfirst(marker,body).start
    body = replace(body,marker=>search*marker;count=1)
    body = replace(body,"for it in 1:maxit"=>"for it in 1:maxit\n paired=false",
        "force_reassemble = did_cauchy || did_crease"=>"force_reassemble = paired || did_cauchy || did_crease",
        "if step_conv || qs_conv || res_conv"=>"if !paired && (step_conv || qs_conv || res_conv)")
    replace(body,r"return (\(converged = [^\n]+\))" => s"return Main.stop_at_result(\1)")
end

function run_probe(root,lit,out)
    try
        replay(root,lit,out,"step","134")
    catch err
        err isa EndSolve || rethrow()
    end
    @assert length(result)==1 && !isempty(pairs)
    for (name,rows) in (("result",result),("pairs",pairs),("updates",corrections)),row in rows
        Experiment.append_row(joinpath(out,name*".csv"),row)
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    install_observer(ARGS[1];transform=paired_search)
    Base.invokelatest(run_probe,ARGS...)
end
