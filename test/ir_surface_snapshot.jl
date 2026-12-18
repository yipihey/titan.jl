# Estimate the surface pressure from the saved directional means.
# Distinct from the exact assembled stage measurement in hot_background.jl.
using Titan, SHA, LinearAlgebra
using Titan.Constants: C_LIGHT, A_RAD
using Titan.MultigroupRad: planck_dB_group_fracs!, planck_group_fracs!
import Titan.TimeRays as Rays

function surface_snapshot(file; scan=false)
    st,cfg=Titan.load_checkpoint(file)
    rad=cfg.radiation
    @assert rad.outer_bc==:cmb && rad.transient_ir && rad.matched_ir
    @assert cfg.mesh.mode==:eulerian && cfg.mesh.outer_bc==:inflow && st.u[end]<0
    T=rad.t_cmb
    bath=A_RAD*T^4*planck_group_fracs!(zeros(rad.ngroups),T,rad.ngroups,rad.edges_ev)[1]
    edge=(4/3)*A_RAD*T^4*planck_dB_group_fracs!(zeros(rad.ngroups),T,rad.ngroups,rad.edges_ev)[1]-(4/3)*bath
    geo=Rays.geometry(st.r,rad.ir_rings)
    field=Rays.field(geo.disk,st.ir_history)
    Rays.moments!(field,geo.disk)
    f=Rays.factors!(zeros(st.nz),geo,field,bath)[end]
    u=st.u[end]
    F=st.F[1,end]
    excess=((st.E[1,end]-bath)+st.ir_lo[end])/bath
    pressure=u*(f*st.E[1,end])
    net=(F+u*edge)+u*bath+pressure
    row=(;step=st.step,time_s=st.time,time_lo_s=st.time_lo,T,incident=C_LIGHT*bath/4,
      crossing_s=st.r[end]/C_LIGHT,T_min=minimum(st.T),T_outer=st.T[end],
      excess,f,comoving=F,advection=u*bath,pressure,edge=u*edge,net,
      sha256=bytes2hex(open(sha256,file)))
    scan || return row
    @assert rad.edges_ev[1:2]==[0.7551,11.2] && rad.ngroups==6 && st.r[1]==0
    # Ray histories store signed differences already. Energy moments
    # store totals, so subtract the bath before adding the low word.
    zones=((st.E[1,:].-bath).+st.ir_lo)./bath
    rays=min(minimum(field.inward.+field.in_lo),minimum(field.outward.+field.out_lo))/bath
    (;row...,st.nz,centre_K=first(st.T),min_zone=minimum(zones),min_ray=rays,
      outer_E2=st.E[2,end],outer_LW=st.E[3,end],peak_LW=maximum(st.E[3,:]))
end

@assert Threads.nthreads()==BLAS.get_num_threads()==1
scan=!isempty(ARGS) && first(ARGS)=="--scan"
scan && popfirst!(ARGS)
for (i,file) in enumerate(ARGS)
    row=surface_snapshot(file;scan)
    i==1 && println(join(keys(row),','))
    println(join(values(row),','))
end
