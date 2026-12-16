# Re-evaluate material momentum and continuity at a saved mixed IR endpoint.
# No step is taken. Keep every interior face, including the first off-centre
# face, and both sides of each dual control volume.
using HDF5
include("cloud_velocity.jl")
include("replay_tables.jl")
include("ir_stream_restart.jl")
include("stream_checkpoint.jl")

function support_rows(st,cfg,bc,L,out)
    @assert cfg.mesh.regular_centre && st.r[1]==0 && cfg.mesh.inner_mass==0
    # Wall unknowns are solved by Newton. Retain the recorded defects,
    # require zero mass flux and check their effect on first-zone sums.
    @assert abs(st.u[1])+abs(st.u[2])==abs(st.u[2])
    @assert abs(st.m[1])+st.m[2]==st.m[2]
    @assert cfg.hydro.gravity==:newtonian && bc.ext_halo!==nothing
    old=Titan.Residuals.build_old_stage(st,cfg;ir_snapshot=true)
    sink=Titan.Trbdf2._line_snapshot(st,old,cfg,bc,L,st.dt_next,1.,nothing)
    w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    f=sink[:momentum]
    @assert w.dmθ==w.dmn && w.Tθ==st.T && w.dmdt[1]==0
    for k in 1:st.nz-1
        j=k+1
        budget=face_velocity_rate(st,cfg,L,sink,k)
        # Fixed-face mass flux is positive outward. The two fluxes of
        # momentum are evaluated at the centres of adjacent shells.
        row=(;budget...,time_lo_s=st.time_lo,dt=st.dt,cs=w.csθ[k],cs_right=w.csθ[j],
            p=w.pθ[k],p_right=w.pθ[j],pt=w.Ptθ[k],pt_right=w.Ptθ[j],
            halo=halo_mass(bc.ext_halo,st.r[j]),flow=w.dmdt[j],
            left=w.dm_z[k],right=w.dm_z[j],ul=w.u_z[k],ur=w.u_z[j],
            radiation=f.radiation[k],viscosity=f.viscosity[k],advection=f.advection[k])
        @assert all(isfinite,values(row)) && row.cs>0 && row.cs_right>0
        Experiment.append_row(joinpath(out,"faces.csv"),row)
    end
end

function support_history(lit,root,pin,schedule,series,out,origin,first_step,last_step)
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    contract=mixed_trial_contract(stream_contract(root,pin,schedule,128,true),origin)
    @assert origin<first_step<=last_step
    mkdir(out)
    for n in first_step:last_step
        packet=native_trial(series,n,contract)
        st=packet.st
        @assert st.step==n && packet.cfg==cfg && st.dt>0
        support_rows(st,cfg,bc,Experiment.check_layout(st,cfg),out)
        Experiment.append_row(joinpath(out,"sources.csv"),
            (;step=n,checkpoint=packet.digest,origin_u=st.u[1],origin_m=st.m[1]))
    end
    verify_cloud_inputs(root,pin,0,23)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==9 || error("Expected TABLES ROOT PIN SCHEDULE SERIES OUT ORIGIN FIRST LAST")
    support_history(ARGS[1:6]...,parse.(Int,ARGS[7:9])...)
end
