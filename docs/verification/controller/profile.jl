# From a Titan checkout, run this file with the desired fixture as ARGS[1].
# Resolve against pwd so the same probe can measure older worktrees.
include(joinpath(pwd(),"scripts","experiment.jl"))
using .Experiment, Titan

function measure(label)
    st,cfg,bc = Experiment.reference(label,-1.0)
    L = EqLayout(cfg)
    nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    println((;step=st.step,neq=L.neqn,state=Base.summarysize(st),
             workspace=Base.summarysize(nk),dt=st.dt_next))
    for i in 1:5
        t = @timed advance_step!(st,nk,cfg,bc,L)
        println((;i,step=st.step,time=st.time,T=st.T[1],rho=st.rho[1],
                 res=t.value,wall=t.time,allocated=t.bytes,gc=t.gctime,
                 peak=Int(Sys.maxrss()),workspace=Base.summarysize(nk)))
        flush(stdout)
        t.value.ok || error("Failed at step $(st.step)")
    end
end

measure(only(ARGS))
