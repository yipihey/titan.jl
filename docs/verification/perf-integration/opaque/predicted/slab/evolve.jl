# Two planar grey half-slabs. Interior radiation and material evolve together.
using Titan
using Titan.Constants: A_RAD, C_LIGHT
using Titan.EnergyLedger: check_trbdf2_energy

function evolve(n,parts,slab,mirror,tie)
    hot = 1e4
    density = 1e-8
    # Set the initial hot mass opacity to 1 cm²/g. Each side spans eight
    # hot mean free paths. Use the same physical clock at every resolution.
    mfp = 1/density
    duration = mfp/(4C_LIGHT)
    dx = 8mfp/n
    dt = duration/parts
    cfg = TitanConfig(
        mesh=MeshConfig(geometry=:planar,mode=:eulerian,regular_centre=false,outer_bc=:wall),
        hydro=HydroConfig(gravity=:none),
        radiation=RadiationConfig(enabled=true,ngroups=1,edges_ev=Float64[],slab_flux=slab,
                                  t_cmb=0.,flux_tie_hi=tie ? 1. : 0.),
        microphysics=MicrophysicsConfig(eos=:ideal,mu_ideal=1.,opacity=:powerlaw,
            kappa_const=hot^3.5/density,kinetics=:none,include_deuterium=false,
            include_nucnet=false,include_neutrinos=false),
        convection=ConvectionConfig(enabled=false),
        solver=SolverConfig(integrator=:trbdf2,dt_init=dt,dt_max=dt,newton_tol=1e-9))
    bc = BoundarySpec(inner_kind=:wall,outer_kind=:wall,rad_inner=:reflect,rad_outer=mirror ? :reflect : :cmb,T_rad_outer=0.)
    st = SimState(2n,cfg)
    st.r .= (0:2n).*dx
    st.rho .= density
    st.rho[n+1:end] ./= 1000
    st.T .= hot
    st.T[n+1:end] ./= 1.5
    st.E[1,:] .= A_RAD .* st.T.^4
    st.m[1] = 0.
    st.m[2:end] .= cumsum(st.rho .* dx)
    st.dt_next = dt
    E0 = A_RAD*hot^4
    right = sum(st.E[1,n+1:end])
    stage = copy(st)
    L = EqLayout(cfg)
    nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    imbalance = 0.
    while st.time < duration
        prev = copy(st)
        r = Titan.Trbdf2.advance_step!(st,nk,cfg,bc,L;st_g_out=stage,target=duration)
        @assert r.ok && r.mode==:trbdf2 && st.time>prev.time
        ledger = check_trbdf2_energy(prev,stage,st,cfg,bc,r.dt_used)
        imbalance += abs(ledger.imbalance)
        @assert all(>(0),st.E) && all(>(0),st.T) && all(>(0),st.rho)
        @assert st.F[1]==0 && (!mirror || st.F[end]==0) && st.u[1]==st.u[end]==0
    end
    @assert st.time==duration && st.time_lo==0
    gain = dx*(sum(st.E[1,n+1:end])-right)
    row = (mirror,tie,slab,n,parts,st.step,st.time,st.F[1,n+1]/(C_LIGHT*E0),gain/(C_LIGHT*E0*duration),
           st.T[n],st.T[n+1],st.u[n+1],imbalance/(C_LIGHT*E0*duration))
    println(join(row,','))
    flush(stdout)
end

println("mirror,tie,slab,n,parts,steps,time_s,flux,gain,T_left,T_right,velocity,ledger")
for (mirror,tie) in ((true,true),(false,true),(true,false),(false,false))
    for n in (4,8,16,32,64,128), slab in (true,false), parts in (16,32)
        evolve(n,parts,slab,mirror,tie)
    end
end
