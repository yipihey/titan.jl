using Titan
include(joinpath(pwd(),"scripts","experiment.jl"))
function probe(dir,t)
    st,cfg,bc = Experiment.restore(dir;exact_runtime=true)
    L = Experiment.check_layout(st,cfg)
    lines = Titan.Trbdf2.H2Coupling(Experiment.H2Inputs.load(t),st.nz)
    nk = Titan.NewtonKrylov.NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    println((;st.step,st.dt_next))
    flush(stdout)
    result = Titan.Trbdf2.advance_step!(st,nk,cfg,bc,L;lines,st_g_out=copy(st))
    println(result)
end
probe(ARGS...)
