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
