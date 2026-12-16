# Offline direct LW sensitivity at accepted endpoints. Perturbing a copy
# of group 3 tests the local chemistry only. No trial is advanced.
using HDF5
include("cloud_energy.jl")
include("verified_cloud.jl")
include("replay_tables.jl")
include("ir_stream_restart.jl")
include("stream_checkpoint.jl")
using Titan.AtomicData: h2_lw_shield
using Titan.Constants: EV_ERG, H_PLANCK
using Titan.PrimordialNet: I_H2, get_photo_table

function exposure(lit,root,pin,schedule,series,out,first_step,last_step)
    verify_cloud_inputs(root,pin,0,23)
    ref,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    L=Experiment.check_layout(ref,cfg)
    contract=stream_contract(root,pin,schedule,128,true)
    edges=cfg.radiation.edges_ev
    @assert L.ng==6 && get_photo_table(L.ng,edges).g_lw==3
    @assert edges[2:3]==[11.2,13.58993546844375]
    width=(edges[3]-edges[2])*EV_ERG/H_PLANCK
    c=1.38e-12*C_LIGHT/(4π*1e-21*width)
    function probe(st)
        (;w,sink)=cloud_snapshot(st,cfg,bc,L)
        @assert w.Eθ[3,:]==st.E[3,:] && w.Tθ==st.T
        n=0.5 .* sink[:nH_tot] .* w.xθ[I_H2,:]
        shield=h2_lw_shield.(w.N_H2_col,w.Tθ)
        (;n,shield,rate=getproperty.(sink[:h2_sources],:lw))
    end
    @assert 0<first_step<=last_step
    mkdir(out)
    for step in first_step:last_step
        packet=native_trial(series,step,contract)
        st=packet.st
        @assert st.step==step && packet.cfg==cfg && st.dt>0
        base=probe(st)
        # Doubling is exact in binary and preserves nonnegative energies.
        # The forward term is linear in E at fixed material and column.
        bright=copy(st)
        bright.E[3,:] .*= 2
        other=probe(bright)
        @assert other.n==base.n && other.shield==base.shield
        direct=zeros(st.nz)
        for k in 1:st.nz
            shield,n,E=base.shield[k],base.n[k],st.E[3,k]
            @assert 0<shield<=1 && n>0 && E>=0 && isfinite(E)
            unshielded=st.dt*c*E
            direct[k]=unshielded*shield
            net=st.dt*base.rate[k]/n
            measured=st.dt*(base.rate[k]-other.rate[k])/n
            # Same roundoff test as lw_material_response.jl. Account for
            # cancellation of the reverse term in the two measured rates.
            scale=st.dt*(abs(base.rate[k])+abs(other.rate[k]))/n+direct[k]
            @assert isfinite(scale) && abs(measured-direct[k])<=32eps()*scale
            Experiment.append_row(joinpath(out,"shells.csv"),
                (;step,k,st.dt,E,shield,unshielded,direct=direct[k],net,measured))
        end
        peak,zone=findmax(direct)
        Experiment.append_row(joinpath(out,"peak.csv"),
            (;step,st.dt,peak,zone,centre=direct[1],max_unshielded=st.dt*c*maximum(st.E[3,:])))
    end
    verify_cloud_inputs(root,pin,0,23)
end

length(ARGS)==8 || error("Expected TABLES ROOT PIN SCHEDULE SERIES OUT FIRST LAST")
exposure(ARGS[1:6]...,parse.(Int,ARGS[7:8])...)
