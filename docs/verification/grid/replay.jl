# Run from either checkout using the same probe and a fresh output path.
include(joinpath(pwd(),"scripts","experiment.jl"))
using Titan

function replay(label,out,steps)
    steps > 0 || error("Expected a positive step count")
    st,cfg,bc = Experiment.reference(label,-1.0)
    cfg.mesh.mode == :eulerian && !cfg.hydro.hydrostatic || error("Expected dynamic Eulerian hydro")
    L = EqLayout(cfg)
    nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    grid = copy(st.r)
    stage = copy(st)
    mkdir(out)
    for i in 1:steps
        r = advance_step!(st,nk,cfg,bc,L;st_g_out=stage)
        r.ok || error("Failed at step $i with $(r.mode)")
        changed = count(st.r .!= grid)
        stage_changed = r.mode == :trbdf2 ? count(stage.r .!= grid) : missing
        max_shift_cm = maximum(abs,st.r-grid)
        println((;i,r,st.time,T=st.T[1],rho=st.rho[1],r0=st.r[1],changed,stage_changed,max_shift_cm))
        flush(stdout)
        save_checkpoint(joinpath(out,"$i.h5"),st,cfg)
    end
end
replay(ARGS[1],ARGS[2],parse(Int,ARGS[3]))
