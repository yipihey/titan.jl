# Inspect the actual shielding and stiff reaction balance at saved Run 84 states.
include("check_lw_competition.jl")
using LinearAlgebra: BLAS

function native_competition(lit,run,pin,out,lo,hi)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    verify_cloud_inputs(run,pin,lo,hi)
    cfg=Titan.load_config(joinpath(run,"config.toml"))
    bc=Experiment.read_boundary(joinpath(run,"boundary.toml"))
    replay_tables(lit,cfg)
    edges=cfg.radiation.edges_ev
    @assert cfg.microphysics.include_deuterium && edges[2:3]==[11.2,13.58993546844375]
    c=1.38e-12*C_LIGHT/(4π*1e-21*((edges[3]-edges[2])*EV_ERG/H_PLANCK))
    mkdir(out)
    for step in lo:hi
        st=archived_cloud_state(run,cfg,step)
        L=Experiment.check_layout(st,cfg)
        (;w,sink)=cloud_snapshot(st,cfg,bc,L)
        @assert st.T==w.Tθ && st.rho==w.dθ && st.E[3,:]==w.Eθ[3,:]
        direct=zeros(st.nz)
        for k in 1:st.nz
            row=compete(st,cfg,w,sink,k,c)
            unshielded=c*st.E[3,k]*st.dt
            direct[k]=unshielded*row.shield
            @assert isfinite(direct[k]) && 0<=direct[k]<=unshielded
            Experiment.append_row(joinpath(out,"pairs.csv"),
                (;row...,E=st.E[3,k],unshielded,direct=direct[k]))
        end
        # Preserve the reduced flux. Probe copies after finishing with w,
        # since cloud_snapshot may reuse its scratch buffers.
        a=lw_probe(st,cfg,bc,L)
        bright=copy(st)
        bright.E[3,:] .*= 2
        bright.F[3,:] .*= 2
        b=lw_probe(bright,cfg,bc,L)
        resp=exchange_response(st,a,b)
        for k in 1:st.nz
            measured=st.dt*(a.rate[k]-b.rate[k])/a.n[k]
            scale=st.dt*(abs(a.rate[k])+abs(b.rate[k]))/a.n[k]+direct[k]
            @assert isfinite(scale) && abs(measured-direct[k])<=32eps()*scale
        end
        pressure,zone=findmax(abs.(b.exchange.pressure.-a.exchange.pressure)./a.exchange.pressure)
        peak,k=findmax(direct)
        j=resp.shell
        scale=st.dt/a.exchange.cs[j]^2
        absorption=scale*(b.exchange.absorption[3,j]-a.exchange.absorption[3,j])
        emission=scale*(b.exchange.emission[3,j]-a.exchange.emission[3,j])
        line=scale*(b.exchange.lines[3,j]-a.exchange.lines[3,j])
        # Measure a small relative field error independently. The native
        # residual tolerance is a convenient scale, not a field error bound.
        small=copy(st)
        small.E[3,:] .*= 1+cfg.solver.newton_tol
        small.F[3,:] .*= 1+cfg.solver.newton_tol
        near=exchange_response(st,a,lw_probe(small,cfg,bc,L))
        Experiment.append_row(joinpath(out,"response.csv"),
            (;step,st.dt,peak,k,resp...,pressure,zone,absorption,emission,line,
              small_heat=near.thermal,small_shell=near.shell,small_force=near.momentum))
    end
    verify_cloud_inputs(run,pin,lo,hi)
end

native_competition(ARGS[1:4]...,parse.(Int,ARGS[5:6])...)
