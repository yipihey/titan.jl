# Central gas power on fixed Eulerian snapshots of the power-matched run.
using Titan
include(joinpath(pkgdir(Titan),"scripts","cloud_energy.jl"))
include("../scripts/replay_tables.jl")
using Titan.Constants: G_NEWTON
using Titan.Gravity: halo_potential,halo_mass
using LinearAlgebra: BLAS

function centre(st,cfg,bc,w)
    @assert cfg.radiation.matched_ir && cfg.hydro.compatible_gravity_work
    @assert st.r[1]==w.dmdt[1]==0 && st.u[2]<0 && w.dmdt[2]<0
    h=bc.ext_halo
    u,r,m=st.u,st.r,st.m
    mass=w.dmn[1]
    dual=(mass+w.dmn[2])/2
    rate=w.dmdt[2]
    # Change in gravitational binding energy under a unit transfer
    # out of shell 1. Half of the mass at face 2 moves to face 3,
    # half moves from the centre. The potential of face 2 also changes.
    jump=(halo_potential(h,r[3])-halo_potential(h,r[1]))/2 +
         G_NEWTON*(dual/r[2] - m[3]/(2r[3]))
    g=G_NEWTON*(m[2]+halo_mass(h,r[2]))/r[2]^2
    binding=-rate*jump
    kinetic=-dual*u[2]*g
    correction=(binding-kinetic)/(2dual)
    # The first Eulerian mass flux is inward, with cell 2 as donor.
    adv=(w.dm_z[1]*(u[2]-u[1])*((u[1]+u[2])/2-w.u_z[1])-rate*(u[3]-u[2])^2/8)/mass
    # Independent sign and partition check against the assembled operator.
    L=Experiment.check_layout(st,cfg)
    residual=zeros((st.nz+1)*L.neqn)
    Titan.Gravity.add_gravity_work!(residual,L,r,m,u,w.dmn,w.dmdt,h)
    assembled=-residual[L.it]/mass
    (;step=st.step,origin=u[1],rate,jump,dual,g,binding,kinetic,correction,assembled,adv,
        nuclear=w.eps_n_z[1],jeans=w.csθ[1]*sqrt(π/(G_NEWTON*st.rho[1]))/r[2])
end

function gravity_history(lit,root,out,first=155,last=190)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    replay_tables(lit,root)
    rates=NamedTuple[]
    energy_history(root,out,first,last,3;observe=(args...)->push!(rates,centre(args...)))
    for row in rates
        Experiment.append_row(joinpath(out,"gravity.csv"),row)
    end
end

length(ARGS) in (3,5) || error("Expected LIT RUN OUTPUT [FIRST LAST]")
gravity_history(ARGS[1:3]...,parse.(Int,ARGS[4:end])...)
