# Isolate accuracy retries from repeated gas solves on Run 102. Each replay
# starts from its own original checkpoint with fresh nonlinear and H₂ caches.
include("precision_newton.jl")
include("lw_error_terms.jl")

const refreshes = NamedTuple[]
function refreshed(dt,theta,b,predicted)
    push!(refreshes,(;call=calls[],dt,theta,b.solves,b.newton,b.gmres,b.relative,
                       b.thermal,b.thermal_zone,b.held,b.escaped,predicted))
end

function retry_series(lit,root,out,targets...)
    @assert !isempty(targets)
    mkdir(out)
    for step in targets
        calls[] = 0
        for v in (starts,endings,closures,history,refreshes)
            empty!(v)
        end
        @assert isempty(peaks)
        dir = joinpath(out,"step$step")
        replay_newton(lit,root,dir,step)
        @assert length(history)==26 && all(r->r.step==parse(Int,step),history)
        @assert all(r->r.emax>r.limit,history[1:13])
        @assert all(r->r.emax<=r.limit,history[14:end])
        for (name,rows) in (("peaks",history),("refreshes",refreshes)), row in rows
            Experiment.append_row(joinpath(dir,name*".csv"),row)
        end
        println("Reproduced ",step)
        flush(stdout)
    end
end

install_newton(refresh="Main.refreshed(dt,θ,balance,predicted)")
install_error_trace()
Base.invokelatest(retry_series,ARGS...)
