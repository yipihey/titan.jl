# Start an isolated whole-ray experiment at the verified hot cloud state.
# Only the H2 line kernel differs from the original project. Authenticate
# the input with its own solver, then record the new solver on all outputs.
using SHA
@assert basename(PROGRAM_FILE)=="ir_mixed_trial.jl"
const ray_parent="408ad9022441e6d7d451245506752be59d67f7081f9cedb0a21e9d9e65eee70c"
const ray_kernel=(
    ("src/kinetics/H2Lines.jl",
     "b5150f24a73113f99a9b4fefa923a2f3dd550881911d52af22cb4a9f82669fb7",
     "d1af75db9f2c613493be8df52c3d31a01f3bd09863544d3016da645c3c012d67"),
    ("src/kinetics/H2Formal.jl",
     "9b8ad97087c666fb839c4034bd2d5cb10c4445086a9932d2ea05bba9793d5252",
     "0333910f7356e12a4d2ccca23e9cf5d6b5bead6e0c55800da4103405bc8ba255"))
const ray_driver=bytes2hex(open(sha256,@__FILE__))

function trial_read(path::String,cfg,initial,contract::Dict)
    pinned("ir_mixed_trial.jl","a251d328fb9a7544c570b95a8f8221bca7ced7296fe590b0e343c00c42abb35a")
    @assert Experiment.digest(@__FILE__)==ray_driver
    @assert realpath(pkgdir(Titan))==realpath(dirname(Base.active_project()))
    input=deepcopy(contract)
    start=Experiment.digest(joinpath(path,"stream.h5"))==ray_parent
    for (file,before,after) in ray_kernel
        @assert contract["solver"][file]==after
        if start
            input["solver"][file]=before
        end
    end
    if !start
        input["methods"][basename(@__FILE__)]=ray_driver
        input["ray_parent"]=ray_parent
    end
    state=invoke(trial_read,NTuple{4,Any},path,cfg,initial,input)
    @assert start ? state[1].step==291 : state[1].step>291
    contract["methods"]=input["methods"]
    contract["methods"][basename(@__FILE__)]=ray_driver
    contract["format"]=input["format"]
    contract["ancestor"]=input["ancestor"]
    contract["ray_parent"]=ray_parent
    state
end
