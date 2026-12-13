# A controlled experiment starting from the exact initial red state.
# Use the solver tree archived with Run 49. No solver code is replaced.
using Titan
using Titan.Trbdf2: H2Coupling, initialize_h2!
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("verified_cloud.jl")
include("replay_tables.jl")

function momentum_config(original)
    d = Titan.Config.config_to_dict(original)
    r = d["radiation"]
    r["flux_tie_hi"]>0 || error("Expected the original thin flux constraint")
    r["flux_tie_hi"] = 0.0
    cfg = Titan.Config.config_from_dict(d)
    Titan.Config.config_to_dict(cfg)==d || error("Unexpected configuration change")
    cfg
end

function momentum_control(tables,root,manifest,out)
    source = joinpath(root,"source")
    realpath(pkgdir(Titan)) == realpath(source) || error("Run with the archived solver project")
    verify_cloud_inputs(root,manifest,0:0)
    ref = Experiment.restore(root;exact_runtime=true)
    initial,c = load_checkpoint(joinpath(root,"ck","ck_000000000.h5"))
    c==ref.cfg && initial.step==0 && initial.r==ref.st.r && initial.r[1]==0 &&
        c.convection.enabled && c.hydro.compatible_gravity_work && uses_cia(c) ||
        error("Expected the original coupled fixed-grid cloud")
    cfg = momentum_config(c)
    lines = H2Coupling(replay_tables(tables,cfg),initial.nz)
    prob = (;st=copy(initial),cfg,bc=ref.bc)
    initialize_h2!(prob.st,cfg,prob.bc,lines)
    isequal(initial,prob.st) || error("Initialization changed the reference cloud")
    # Same early physical target and budgets as the original red run.
    target = 1.7134386404043484e11
    mkdir(out)
    mkdir(joinpath(out,"ck"))
    Experiment.initialize(out,prob)
    for file in ("cloud_momentum_control.jl","verified_cloud.jl","replay_tables.jl")
        cp(joinpath(@__DIR__,file),joinpath(out,file))
    end
    cp(manifest,joinpath(out,"parent.sha256"))
    Experiment.toml(joinpath(out,"control.toml"),Dict("parent"=>abspath(root),
        "parent_provenance_sha256"=>Experiment.digest(joinpath(root,"provenance.json")),
        "target_s"=>target,"flux_tie_hi"=>cfg.radiation.flux_tie_hi))
    Experiment.run(out,prob,128,2300.,1,1,target;lines)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==4 || error("Expected TABLES FIT PARENT_PREFIX NEW_OUT")
    momentum_control(ARGS...)
end
