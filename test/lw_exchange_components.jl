# Resolve the fixed-material sensitivity into signed contributions.
# Positive terms heat the gas. No modified state enters a time step.
include("../scripts/stream_lw_exposure.jl")
using LinearAlgebra: BLAS

function components(lit,root,out,numbers...)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && !ispath(out)
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    @assert cfg.radiation.edges_ev[2:3]==[11.2,13.58993546844375]
    replay_tables(lit,cfg)
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    for step in parse.(Int,numbers)
        st=archived_cloud_state(root,cfg,step)
        prev=archived_cloud_state(root,cfg,step-1)
        @assert st.r==prev.r && Titan.State.clock_after(prev.time,prev.time_lo,st.dt)==(st.time,st.time_lo)
        L=Experiment.check_layout(st,cfg)
        base=lw_probe(st,cfg,bc,L)
        a=base.exchange
        for mode in (:held,:relative)
            test=copy(st)
            if mode==:held
                test.E[3,:]=prev.E[3,:]
                test.F[3,:]=prev.F[3,:]
            else
                test.E[3,:].*=1+cfg.solver.newton_tol
                test.F[3,:].*=1+cfg.solver.newton_tol
            end
            perturbed=lw_probe(test,cfg,bc,L)
            b=perturbed.exchange
            response=exchange_response(st,base,perturbed)
            k=response.shell
            scale=st.dt/a.cs[k]^2
            absorption=b.absorption[:,k]-a.absorption[:,k]
            emission=a.emission[:,k]-b.emission[:,k]
            lines=a.lines[:,k]-b.lines[:,k]
            q=absorption+emission+lines
            @assert scale*sum(abs,q) ≈ response.thermal
            for g in eachindex(q)
                Experiment.append_row(out,(;step,mode,k,g,T=st.T[k],cs2=a.cs[k]^2,
                    energy=st.E[3,k],trial=test.E[3,k],shield=base.shield[k],
                    absorption=scale*absorption[g],emission=scale*emission[g],
                    lines=scale*lines[g],net=scale*q[g],response.thermal))
            end
        end
    end
end

components(ARGS...)
