# Advance independently from before the sub-bath temperature excursion.
using Titan, Titan.Trbdf2, TOML
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include(joinpath(pkgdir(Titan),"scripts","replay_tables.jl"))

function interval(root,lit,out)
    @assert Threads.nthreads()==Experiment.BLAS.get_num_threads()==1
    file=joinpath(root,"ck","ck_000007160.h5")
    bd=joinpath(root,"boundary.toml")
    parent=Experiment.digest(file)
    @assert parent=="5bdea4229eedfd61075b7dd56b441e7d614f4236efeea4f33727aa5fd13602c3"
    @assert Experiment.digest(bd)=="0d9e66f2955b3e83e5295dae60440ca19164aef7201ddc50b7ecae684df9d046"
    bc=Experiment.read_boundary(bd)
    st,base=load_checkpoint(file)
    @assert st.step==7160 && base.solver.h2_opaque_core && base.hydro.compatible_gravity_work
    @assert !base.hydro.split_gravity_work && st.T[133]>base.radiation.t_cmb
    opts=Titan.Config.config_to_dict(base)
    opts["hydro"]["split_gravity_work"]=true
    cfg=Titan.Config.config_from_dict(opts)
    @assert Titan.Config.config_to_dict(cfg)==opts
    lines=H2Coupling(replay_tables(lit,cfg),st.nz)
    mkdir(out)
    mkdir(joinpath(out,"ck"))
    prob=(;st,cfg,bc)
    Experiment.initialize(out,prob)
    target=136594683332000.0
    Experiment.toml(joinpath(out,"origin.toml"),Dict("parent_sha256"=>parent,
        "parent_step"=>st.step,"target_s"=>target,"change"=>"hydro.split_gravity_work=true"))
    Experiment.run(out,prob,180,7200.,1,1,target;lines)
    restored=Experiment.restore(out;exact_runtime=true)
    @assert restored.cfg==cfg && isequal(restored.st,st)
    println("Verified checkpoint reload at step ",st.step)
end
interval(ARGS...)
