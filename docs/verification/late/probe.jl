include(joinpath(pwd(),"scripts","experiment.jl"))
using Titan, Titan.EnergyLedger, Titan.StellarDiagnostics
function probe(m)
    (;st,cfg,bc)=Experiment.reference("massive",-1.0)
    L=EqLayout(cfg)
    nk=NKWorkspace(L.neqn,st.nz+1)
    span=2.0^30
    goal=st.time+span
    @show m st.time st.dt_next L cfg.solver
    flush(stdout)
    for i in 1:m+3
        prev=copy(st); stage=copy(st)
        @time r=advance_step!(st,nk,cfg,bc,L;dt_cap=min(span/m,goal-st.time),st_g_out=stage)
        @show r st.time st.ctrl
        flush(stdout)
        r.ok || break
        s=Titan.StellarDiagnostics.surfaces(st,cfg)
        @show st.T[1] st.rho[1] s
        if r.mode==:trbdf2
            e=check_trbdf2_energy(prev,stage,st,cfg,bc,r.dt_used)
            @show e
        end
        flush(stdout)
        save_checkpoint("m$(m)-$i.h5",st,cfg)
        (st.time>=goal || r.dt_used < span/(m*4)) && break
    end
end
for m in parse.(Int,ARGS)
    probe(m)
end
