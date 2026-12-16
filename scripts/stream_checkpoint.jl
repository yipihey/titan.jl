# Read a verified native material state without evolving the radiation history.
# The restart driver independently reconstructs its angular field.
function native_trial(dir,k,contract;prefix="checkpoint")
    path=joinpath(dir,"$prefix-$k")
    file=joinpath(path,"stream.h5")
    digest=chomp(read(joinpath(path,"sha256"),String))
    Experiment.digest(file)==digest || error("Changed checkpoint $k")
    data=h5open(read,file)
    TOML.parse(data["contract"])==contract && data["step"]==k ||
        error("Unexpected checkpoint at $k")
    st,cfg=mktempdir() do tmp
        native=joinpath(tmp,"state.h5")
        write(native,data["native"])
        load_checkpoint(native)
    end
    Experiment.digest(file)==digest || error("Changed during audit")
    (;st,cfg,data,digest)
end

# Diagnostic readers share one list of accepted parents. The integration
# driver has its own immutable contract and validates its own restarts.
function mixed_trial_contract(base,origin)
    trusted=Dict(200=>"a7d65ae7f33e419b4e445df2debd146ef223b6feecdb46a99084322e7d86740b",
                 230=>"47f28a4151c9428b01c0122694e808020d78a4ead50fab615e5274dcb7f08611")
    c=deepcopy(base)
    c["ancestor"]=trusted[origin]
    c["format"]="titan-mixed-characteristics-v1"
    for name in ("ir_mixed_trial","ir_mixed_increment","ir_mixed_response","ir_transport_power",
                 "stream_scatter_adaptive","ir_scatter_acceleration","stream_mixed_probe")
        c["methods"][name*".jl"]=Experiment.digest(joinpath(@__DIR__,name*".jl"))
    end
    c
end
