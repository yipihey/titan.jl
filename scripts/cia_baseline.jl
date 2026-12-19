# Hash line solutions on the pre-CIA and candidate solvers, both with
# CIA absent. Always run from the analysis checkout with --project=SOLVER.
using Titan, SHA
include(joinpath(dirname(Base.active_project()),"scripts","experiment.jl"))
include("verified_cloud.jl")
using Titan.Trbdf2: H2Coupling, _line_snapshot, _transfer!
using Titan.Residuals: build_old_stage

function baseline(root,manifest,tables)
    steps = [0,147,221]
    verify_cloud_inputs(root,manifest,steps)
    data = Experiment.H2Inputs.load(tables)
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    digest(v) = bytes2hex(sha256(reinterpret(UInt8,vec(v))))
    println("step,max_abs_saved_pop_change,populations,luminosity,absorption,emissivity")
    for step in steps
        s,c = load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",step)))
        s.step == step && c.microphysics.h2_tables_sha256 == data.source_sha256 || error("Input mismatch")
        lines = H2Coupling(data,s.nz)
        sink = _line_snapshot(s,build_old_stage(s,c),c,bc,EqLayout(c),s.dt_next,1.,nothing)
        _transfer!(lines,sink,c,bc)
        arrays = (lines.ws.pops,lines.ws.luminosity,sink[:kap_P],sink[:emiss])
        println(join((step,maximum(abs,s.h2_pops .- lines.ws.pops),digest.(arrays)...),','))
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    baseline(ARGS...)
end
