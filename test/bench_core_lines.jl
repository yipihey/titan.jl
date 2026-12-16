# Run the independently checked whole-ray comparison on mixed restart states.
using SHA, HDF5, TOML
const CLOUD = popfirst!(ARGS)
const CANDIDATE = dirname(Base.active_project())
const SCRIPT = joinpath(CANDIDATE,"scripts","compare_h2_sweeps.jl")
const EXPECTED = Dict(
    291=>"408ad9022441e6d7d451245506752be59d67f7081f9cedb0a21e9d9e65eee70c",
    299=>"ee783e30af8d5089a51f1e2e8681d58c4592b9f789dee2a7410ead598ec4c040",
    323=>"6b41b5efdcf1d8a8f32f14abfc8d0b1e253c6fb1ea207505acb5fb09fede1834")
@assert bytes2hex(open(sha256,SCRIPT))=="e3ed3dff85b9cdd1bd40112325bd4515ca92ed0ef562372930f780f3257be362"
include(SCRIPT)
const BASE = abspath(ARGS[1])
for (file,sha) in (("H2Lines.jl","d1af75db9f2c613493be8df52c3d31a01f3bd09863544d3016da645c3c012d67"),
                   ("H2Formal.jl","0333910f7356e12a4d2ccca23e9cf5d6b5bead6e0c55800da4103405bc8ba255"))
    @assert Experiment.digest(joinpath(CANDIDATE,"src","kinetics",file))==sha
end

function inputs(root::String,k::Int,tables,table_root)
    path = joinpath(root,"checkpoint-$k","stream.h5")
    @assert Experiment.digest(path)==EXPECTED[k]
    contract = TOML.parse(h5read(path,"contract"))
    for file in ("src/kinetics/H2Lines.jl","src/kinetics/H2Formal.jl")
        @assert Experiment.digest(joinpath(BASE,file))==contract["solver"][file]
    end
    boundary = joinpath(CLOUD,"boundary.toml")
    @assert Experiment.digest(boundary)==contract["run"]["boundary.toml"]
    st,cfg = mktempdir() do tmp
        native = joinpath(tmp,"state.h5")
        write(native,h5read(path,"native"))
        load_checkpoint(native)
    end
    @assert st.step==k && cfg.microphysics.include_h2_ali
    @assert cfg.microphysics.h2_tables_sha256==tables.source_sha256
    Experiment.CIAInputs.prepare(table_root,cfg,tables)
    bc = Experiment.read_boundary(boundary)
    old = build_old_stage(st,cfg;ir_snapshot=true)
    sink = _line_snapshot(st,old,cfg,bc,EqLayout(cfg),st.dt_next,1.,nothing)
    x = _transfer_inputs(sink,cfg,bc)
    spectrum = _line_continuum(x,tables.model.transitions)
    @assert Experiment.digest(path)==EXPECTED[k]
    (;x,spectrum,st,sha=EXPECTED[k])
end

Base.include(Reference,joinpath(BASE,"src","kinetics","H2Lines.jl"))
Base.invokelatest(main,ARGS)
