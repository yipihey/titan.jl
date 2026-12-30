# Advance independently from before the first recorded IR retry cascade.
using Titan, Titan.Trbdf2, TOML
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include(joinpath(pkgdir(Titan),"scripts","replay_tables.jl"))

function interval(root,lit,out)
    @assert Threads.nthreads()==Experiment.BLAS.get_num_threads()==1
    file=joinpath(root,"ck","ck_000007200.h5")
    bd=joinpath(root,"boundary.toml")
    parent=Experiment.digest(file)
    @assert parent=="54762a1f98adfc3c520dea80d3aae5987d77f6a3f64a755a1113b74110f93190"
    @assert Experiment.digest(bd)=="0d9e66f2955b3e83e5295dae60440ca19164aef7201ddc50b7ecae684df9d046"
    bc=Experiment.read_boundary(bd)
    st,base=load_checkpoint(file)
    @assert st.step==7200 && base.solver.h2_opaque_core && base.hydro.compatible_gravity_work
    cfg=base
    @assert cfg.radiation.matched_ir && cfg.radiation.reconstruct_ir
    lines=H2Coupling(replay_tables(lit,cfg),st.nz)
    mkdir(out)
    mkdir(joinpath(out,"ck"))
    prob=(;st,cfg,bc)
    Experiment.initialize(out,prob)
    target=136594683331331.0
    Experiment.toml(joinpath(out,"origin.toml"),Dict("parent_sha256"=>parent,
        "parent_step"=>st.step,"target_s"=>target,"change"=>"full downstream IR matching, no configuration change"))
    Experiment.run(out,prob,180,7200.,1,1,target;lines)
    restored=Experiment.restore(out;exact_runtime=true)
    @assert restored.cfg==cfg && isequal(restored.st,st)
    println("Verified checkpoint reload at step ",st.step)
end
interval(ARGS...)
