# Radiation in a closed, isothermal slab must be independent of a bath
# behind a reflecting boundary. Expose separate gas, energy and flux errors.
using Titan, Test

function slab(mode, bath)
    dt = 1e-4
    cfg = TitanConfig(
        mesh=MeshConfig(geometry=:planar,mode=:eulerian,regular_centre=false),
        hydro=HydroConfig(gravity=:none),
        radiation=RadiationConfig(enabled=true,ngroups=1,edges_ev=Float64[]),
        microphysics=MicrophysicsConfig(eos=:ideal,mu_ideal=1.0,opacity=:constant,
            kappa_const=0.4,kinetics=:none,include_deuterium=false,
            include_nucnet=false,include_neutrinos=false),
        convection=ConvectionConfig(enabled=false),
        solver=SolverConfig(integrator=mode,dt_init=dt,dt_min=dt,dt_max=dt))
    L = EqLayout(cfg)
    st = SimState(3,cfg)
    st.r .= (0., 1e8, 2e8, 3e8)
    st.rho .= 1e-8
    st.T .= 1e4
    st.m .= (0., 1., 2., 3.)
    st.dt_next = dt
    eq = Titan.Constants.A_RAD * st.T[1]^4
    st.E .= eq
    bc = BoundarySpec(inner_kind=:wall, outer_kind=:wall, rad_inner=:reflect,
                      rad_outer=:reflect, T_rad_outer=bath)
    out = copy(st)
    res = Titan.Trbdf2.advance_step!(out,NKWorkspace(L.neqn,st.nz+1),cfg,bc,L)
    @test res.ok && res.dt_used == dt && res.mode == mode
    @test out.F[1] == 0 && out.F[end] == 0
    println((;mode,bath,max_F=maximum(abs,out.F),max_dE=maximum(abs,out.E-st.E),
             max_dT=maximum(abs,out.T-st.T)))
    out
end

@testset "Shielding by a reflecting boundary" begin
    for mode in (:trbdf2, :be)
        cold = slab(mode,54.5)
        hot = slab(mode,1e4)
        @test cold.E == hot.E
        @test cold.F == hot.F
        @test cold.T == hot.T
    end
end
