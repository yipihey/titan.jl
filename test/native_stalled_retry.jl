# Process-local early rejection experiment. The original convergence,
# admissibility, timestep selection and H₂ checks are left intact.
include("native_retry_trace.jl")
using LinearAlgebra: BLAS

const stalls = NamedTuple[]
const screened = first(ARGS)=="--screened"
screened && popfirst!(ARGS)

function reject_stall(body)
    src = trace(body)
    init = "Main.calls[] += 1"
    marker = "            if step_conv\n"
    @assert count(init,src)==count(marker,src)==1
    if !screened
        # The native full-norm screen can bypass the maximum-row test.
        # Inspect tiny fallbacks there too, with acceptance still gated
        # by the exact original condition.
        gate = "step_conv || qs_conv || res_conv"
        final = "if tr_f <= tr_cap"
        @assert count(gate,src)==count(final,src)==1
        src = replace(src,gate=>gate*" || (did_cauchy && dmax_acc <= tol)",
                      final=>final*" && ("*gate*")")
    end
    # A fallback forces fresh assembly on the next iteration. Require
    # another failed Newton search and another small Cauchy correction
    # before considering a retry. Use the larger decrease of the two.
    rule = """
            if did_cauchy && dmax_acc <= tol && isfinite(tr_f) && tr_f > tr_cap
                drop = max(trueres-tr_f,0.0)
                if it==last_small+1 && it<maxit && (maxit-it)*max(last_drop,drop) < tr_f-tr_cap
                    event = (;call=Main.calls[],it,trueres,tr_f,tr_cap,last_drop,drop,dmax_acc)
                    push!(Main.stalls,Main.screened ? event : (;event...,merit1_acc,res_conv))
                    return Main.finish_row((converged=false,niters=it,dmax=dmax_acc,trueres=tr_f,
                                            ncauchy=ncauchy),0,dt,θ,nk.gmres_total)
                end
                last_small,last_drop = it,drop
            end
"""
    replace(src,init=>init*"\n    last_small,last_drop = -1,0.0",marker=>rule*marker)
end

function trials(root,lit,out,steps...)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    mkdir(out)
    for step in steps
        calls[]=0
        foreach(empty!,(history,corrections,starts,endings,stalls))
        @assert isempty(peaks) && isempty(radiation)
        dir=joinpath(out,step)
        execute(root,lit,dir,step)
        for row in stalls
            Experiment.append_row(joinpath(dir,"stalls.csv"),row)
        end
    end
end

install_observer(ARGS[1];transform=reject_stall)
Base.invokelatest(trials,ARGS...)
