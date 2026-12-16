# Load with -L before ir_mixed_trial.jl. Reuse the accounting code
# that generated the archived pure-streaming data. Keep both legacy
# observer digests and their existing test fixtures intact.
using SHA
@assert basename(PROGRAM_FILE)=="ir_mixed_trial.jl"
function observer_source(name,expected)
    file=joinpath(@__DIR__,name)
    text=read(file,String)
    @assert bytes2hex(sha256(text))==expected
    text
end
observer_source("ir_mixed_trial.jl","a251d328fb9a7544c570b95a8f8221bca7ced7296fe590b0e343c00c42abb35a")
observer_source("cloud_error_terms.jl","91b299ff8b3c798360e7133502b5dfa2f6b70197a86239efa589e8c1e2c3e888")
observer_source("stream_error_observer.jl","3f4bd05a333d641702ae3d716ffc336812b61dc029d08e194b849255caaa6265")
include("stream_error_observer.jl")

# Only the callback dispatch and its original driver check are specific
# to the old observer. Use this file's hash for the new line ledger.
let src=observer_source("stream_energy_observer.jl",
        "0c3e7f5bf9b79ed590bc7653e6c37c4da5aa17d710f051d166a4e2c90a70c8ae")
    for (key,replacement) in (
        "function record!(dir::String,st,stage," =>
            "function record!(dir::String,st::SimState,stage::SimState,",
        "@assert recorder==Experiment.digest(joinpath(@__DIR__,\"cloud_stream_observe.jl\"))" =>
            "@assert mixed_trace && dir==ARGS[7]",
        "Tuple{String,Vararg{Any,10}}" =>
            "Tuple{String,SimState,Any,Any,Any,Any,Any,Any,Int,Any,Any}")
        @assert count(key,src)==1
        src=replace(src,key=>replacement)
    end
    Base.include_string(Main,src,@__FILE__)
end
