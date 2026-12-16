# Load with -L before cloud_stream_observe.jl for a separate diagnostic
# replay. The estimator and all timestep decisions stay unchanged.
using Titan
include("cloud_error_terms.jl")
install_error_trace()

function record!(dir::String,st::SimState,stage,before,L,r,s,measured,nlinear::Int,cfg,bc)
    @assert basename(PROGRAM_FILE)=="cloud_stream_observe.jl"
    invoke(record!,Tuple{String,Vararg{Any,10}},dir,st,stage,before,L,r,s,measured,nlinear,cfg,bc)
    @assert !isempty(history) && all(x->x.step==st.step,history)
    @assert last(history).emax==r.err_est && last(history).dt==st.dt
    # The parent is replayed in a temporary directory and checked by
    # the existing driver. Persist only the subsequent attempts.
    if dir==ARGS[6]
        for row in history
            Experiment.append_row(joinpath(dir,"errors.csv"),row)
        end
    end
    empty!(history)
end
