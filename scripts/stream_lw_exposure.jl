# Offline direct LW sensitivity at accepted endpoints. Perturbing a copy
# of group 3 tests local rates only. No trial is advanced.
using HDF5
include("cloud_energy.jl")
include("verified_cloud.jl")
include("replay_tables.jl")
include("ir_stream_restart.jl")
include("stream_checkpoint.jl")
using Titan.AtomicData: h2_lw_shield
using Titan.Constants: EV_ERG, H_PLANCK
using Titan.PrimordialNet: I_H2, get_photo_table

function local_exchange(st,w)
    # Keep terms separate. Subtracting total gas residuals loses the
    # weak-band signal when other sources dominate.
    @assert w.Fθ[3,:]==st.F[3,:] && w.dθ==st.rho && all(>(0),w.csθ)
    @assert w.csθ==sqrt.((5/3) .* w.pθ ./ st.rho)
    absorption=C_LIGHT .* w.kap_E .* w.Eθ
    lines=w.Λ_line ./ reshape(st.rho,1,:)
    force=w.chi_mom[:,2:st.nz] .* w.Fθ[:,2:st.nz] ./ C_LIGHT
    (;absorption,emission=copy(w.emiss),lines,force,cs=copy(w.csθ),
      pressure=copy(w.pθ),x=copy(w.xθ),Y=copy(w.Yθ))
end

function exchange_response(st,base,held)
    a,b=base.exchange,held.exchange
    @assert base.n==held.n && base.shield==held.shield && a.x==b.x && a.Y==b.Y
    # Frozen endpoint exposure over dt, scaled to the local acoustic
    # energy and the smaller adjacent sound speed at interior faces.
    heat=(b.absorption.-a.absorption).-(b.emission.-a.emission).-(b.lines.-a.lines)
    energy=st.dt .* vec(sum(abs,heat;dims=1)) ./ a.cs.^2
    impulse=st.dt .* vec(sum(abs,b.force.-a.force;dims=1)) ./ min.(a.cs[1:end-1],a.cs[2:end])
    @assert all(isfinite,energy) && all(isfinite,impulse)
    thermal,shell=findmax(energy)
    momentum,index=findmax(impulse)
    (;thermal,shell,momentum,face=index+1)
end

function exchange_change(st,base,held,out)
    a,b=base.exchange,held.exchange
    response=exchange_response(st,base,held)
    # The non-LTE pressure includes the radiation-dependent occupation
    # correction. Record each change and use the unperturbed scale below.
    for k in eachindex(a.cs)
        a.pressure[k]==b.pressure[k] && continue
        Experiment.append_row(joinpath(out,"pressure.csv"),(;st.step,k,rho=st.rho[k],
            p=a.pressure[k],held_p=b.pressure[k],cs=a.cs[k],held_cs=b.cs[k]))
    end
    Experiment.append_row(joinpath(out,"exchange.csv"),(;st.step,st.dt,response...))
end

function lw_probe(st,cfg,bc,L;exchange=true)
    (;w,sink)=cloud_snapshot(st,cfg,bc,L)
    @assert w.Eθ[3,:]==st.E[3,:] && w.Tθ==st.T
    n=0.5 .* sink[:nH_tot] .* w.xθ[I_H2,:]
    shield=h2_lw_shield.(w.N_H2_col,w.Tθ)
    (;n,shield,rate=getproperty.(sink[:h2_sources],:lw),
      exchange=exchange ? local_exchange(st,w) : nothing)
end

function exposure(lit,root,pin,schedule,series,out,first_step,last_step,parent=nothing)
    verify_cloud_inputs(root,pin,0,23)
    ref,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    L=Experiment.check_layout(ref,cfg)
    contract=stream_contract(root,pin,schedule,128,true)
    previous=nothing
    if parent!==nothing
        origin=first_step-1
        start=native_trial(parent,origin,contract)
        contract=mixed_trial_contract(contract,origin)
        @assert start.cfg==cfg && start.digest==contract["ancestor"]
        previous=start.st
    end
    edges=cfg.radiation.edges_ev
    @assert L.ng==6 && get_photo_table(L.ng,edges).g_lw==3
    @assert edges[2:3]==[11.2,13.58993546844375]
    width=(edges[3]-edges[2])*EV_ERG/H_PLANCK
    c=1.38e-12*C_LIGHT/(4π*1e-21*width)
    probe(st)=lw_probe(st,cfg,bc,L;exchange=!isnothing(parent))
    @assert 0<first_step<=last_step
    mkdir(out)
    for step in first_step:last_step
        packet=native_trial(series,step,contract)
        st=packet.st
        @assert st.step==step && packet.cfg==cfg && st.dt>0
        base=probe(st)
        if previous!==nothing
            @assert previous.step+1==step && previous.r==st.r
            @assert Titan.State.clock_after(previous.time,previous.time_lo,st.dt)==(st.time,st.time_lo)
            held=copy(st)
            held.E[3,:]=previous.E[3,:]
            held.F[3,:]=previous.F[3,:]
            exchange_change(st,base,probe(held),out)
            previous=st
        end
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

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in (8,9) || error("Expected TABLES ROOT PIN SCHEDULE SERIES OUT FIRST LAST [MIXED_PARENT_DIR]")
    exposure(ARGS[1:6]...,parse.(Int,ARGS[7:8])...,ARGS[9:end]...)
end
