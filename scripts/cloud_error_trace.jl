# Record the largest term in each family of the actual TR-BDF2 estimator
# on both accepted and discarded attempts. Run only in an offline process.
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh Julia process")
include("cloud_saved_stages.jl")
include("cloud_gas_rows.jl")
using SHA: sha256

include("cloud_error_terms.jl")
const closures = NamedTuple[]

# Distinguish rejection at the angular check from failure to solve
# the coupled stage. The stepper counts both as Newton retries.
function track_closure(st,dt,theta,status,shared,sink,balance=nothing)
    reason = :material
    relative = thermal = minimum_I = shell = annulus = direction = ""
    if balance !== nothing
        relative,thermal = balance.relative,balance.thermal
        reason = :mean
        if sink[:ir_shift] !== nothing
            reason = status.converged ? :ok : :direction
            h = st.ir_history
            minimum_I = Inf
            i = 0
            for j in 1:st.nz, k in j:st.nz
                i += 1
                for d in 1:2
                    intensity = (sink[:ir_bath]+h[i,d])+h[i,d+2]
                    if intensity < minimum_I
                        minimum_I,shell,annulus,direction = intensity,k,j,d
                    end
                end
            end
            status.converged == (0<=minimum_I<Inf) || error("Angular decision mismatch")
        end
    end
    push!(closures,(;step=st.step+1,dt,theta,shared,reason,status.niters,status.ncauchy,
                     status.trueres,relative,thermal,minimum_I,shell,annulus,direction))
end

function install_closure_trace(root)
    file,body = stage_source(root)
    line = "status = _finish_ir!(status,st,old,sink,L,dt,θ)"
    fail = "result.converged || return status"
    count(line,body)==count(fail,body)==1 || error("Unknown angular check")
    hook = "Main.track_closure(st,dt,θ,status,allow_cross_stage_reuse,sink"
    Base.include_string(Titan.Trbdf2,replace(body,
        fail=>"result.converged || "*hook*")\n        "*fail,
        line=>line*"\n            "*hook*",balance)"),file)
end

function trace_errors(lit,root,pin,out,steps)
    save_stages(lit,root,pin,out,steps)
    for row in history
        Experiment.append_row(joinpath(out,"errors.csv"),row)
    end
    for row in closures
        Experiment.append_row(joinpath(out,"angular.csv"),row)
    end
end

if !isempty(ARGS) && first(ARGS)=="--angular"
    popfirst!(ARGS)
    install_closure_trace(ARGS[2])
end
install_error_trace()
Base.invokelatest(trace_errors,ARGS[1:4]...,parse.(Int,ARGS[5:end]))
