# Load with -L before cloud_stream_observe.jl or ir_mixed_trial.jl for a diagnostic
# replay. The estimator and all timestep decisions stay unchanged.
using Titan
include("cloud_error_terms.jl")
install_error_trace()

const mixed_trace=basename(PROGRAM_FILE)=="ir_mixed_trial.jl"
@assert mixed_trace || basename(PROGRAM_FILE)=="cloud_stream_observe.jl"

if mixed_trace
    # Keep the usual peak over all groups. Also record the independent
    # maximum for each band, even if another band controls the step.
    function track(family::Symbol,k,component,value,weight,scale,before,mid,after)
        args=(k,component,value,weight,scale,before,mid,after)
        invoke(track,NTuple{9,Any},family,args...)
        if family===:E
            invoke(track,NTuple{9,Any},Symbol("E",component),args...)
        end
        nothing
    end
end

function record!(dir::String,st::SimState,stage,before,L,r,s,measured,nlinear::Int,cfg,bc)
    invoke(record!,Tuple{String,Vararg{Any,10}},dir,st,stage,before,L,r,s,measured,nlinear,cfg,bc)
    @assert !isempty(history) && all(x->x.step==st.step,history)
    @assert last(history).emax==r.err_est && last(history).dt==st.dt
    # The parent is replayed in a temporary directory and checked by
    # the existing driver. Persist only the subsequent attempts.
    if dir==ARGS[mixed_trace ? 7 : 6]
        if mixed_trace
            @assert cfg.radiation.edges_ev[2:3]==[11.2,13.58993546844375]
            @assert count(row->row.family===:E3,history)==count(row->row.family===:E,history)>0
        end
        for row in history
            Experiment.append_row(joinpath(dir,"errors.csv"),row)
        end
    end
    empty!(history)
end
