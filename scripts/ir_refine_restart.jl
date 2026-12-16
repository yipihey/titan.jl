# Run the same matched refinement starting at a verified mixed checkpoint.
# Load before mixed_energy_observer.jl so the latter sees the ordinary ARGS.
using SHA
let file=joinpath(@__DIR__,"ir_mixed_refine.jl")
    src=read(file,String)
    @assert bytes2hex(sha256(src))=="accb0cb1a46d88f2175a11e3b2af1b5a53c0e90f7fcab2942432dc2248876fcb"
    # trial_read authenticates the full parent and reconstructs the angular
    # history. Record the exact restart in addition to the original ancestor.
    for (key,val) in (
        "@assert Experiment.digest(joinpath(resume,\"stream.h5\")) in values(inputs)" =>
            "@assert isfile(joinpath(resume,\"stream.h5\"))",
        "records=matched_substeps(st,contract,stop)" => """
            records=matched_substeps(st,contract,stop)
            parent=Experiment.digest(joinpath(resume,"stream.h5"))
            @assert parent!=contract["ancestor"]
            contract["refinement"]["restart"]=parent""")
        @assert count(key,src)==1
        src=replace(src,key=>val)
    end
    Base.include_string(Main,src,@__FILE__)
end
