module BuoyancyPressure
using Test, Titan, ForwardDiff
using Titan.Residuals: _radiation_moments, _tdc_face_geom_sup

@testset "Background radiation stress in buoyancy" begin
    E = [3. 2.; 1. 4.]
    f = [1/3 0.5; 1. 0.25]
    @test _radiation_moments(f,E,1) == (2.,4.)
    @test _radiation_moments(f,E,2) == (2.,6.)
    @test _radiation_moments(fill(1/3,1,1),fill(6.,1,1),1) == (2.,6.)
    @test _radiation_moments(zeros(0,1),zeros(0,1),1) == (0.,0.)
    stress(t) = first(_radiation_moments(f .+ t, E .* (1+t),1))
    @test ForwardDiff.derivative(stress,0.) == 6.

    cfg = Titan.Config.TitanConfig()
    function drive(a,b)
        _tdc_face_geom_sup(1.,0.5,1.,1.,1.,a,b,1.,1.,1.5,1.5,1.,1.,nothing,cfg,true)[end]
    end
    @test drive(2.,2.) == 0.
    @test drive(2.,3.) < 0 < drive(3.,2.)
    @test !isfinite(drive(-1.,-2.))
    @test !isfinite(drive(0.,2.))
end

@testset "Radiative Peclet trapping and supersonic infall TDC stability" begin
    cfg = Titan.Config.TitanConfig(
        mesh = Titan.Config.MeshConfig(geometry = :spherical, mode = :eulerian, regular_centre = false),
        hydro = Titan.Config.HydroConfig(gravity = :newtonian, hydrostatic = false),
        radiation = Titan.Config.RadiationConfig(enabled = true, ngroups = 1),
        microphysics = Titan.Config.MicrophysicsConfig(
            eos = :ideal, opacity = :constant, kappa_const = 0.35, kinetics = :none,
            include_deuterium = false, include_h2_ali = false, include_nucnet = false, include_neutrinos = false),
        convection = Titan.Config.ConvectionConfig(enabled = true, alpha_mlt = 1.5, alpha_t = 0.01, fb_eps = 0.0))
    L = Titan.Residuals.EqLayout(cfg)
    bc = Titan.Residuals.BoundarySpec(inner_kind = :wall, outer_kind = :wall, rad_inner = :reflect, rad_outer = :reflect)

    # 1. Leaky super-Eddington supersonic infall shell (τ_rad ~ 2, Pe_rad ~ 2e-4 << 1, Ma ~ 2, outward ΔP > 0):
    #    must decouple streaming radiation pressure and stay strictly stable (sup_if < 0, F_tdc(w=0) > 0).
    st_inf = Titan.State.SimState(2, cfg)
    st_inf.r .= (2.0e13, 3.0e13, 4.2e13)
    st_inf.m .= (8.0e35, 8.00001e35, 8.00003e35)
    st_inf.rho .= (2.5e-11, 3.8e-11)
    st_inf.T .= (9.0e4, 8.2e4)
    st_inf.E[1, :] .= Titan.Constants.A_RAD .* (st_inf.T .^ 4)
    st_inf.u .= (0.0, -7.0e6, 0.0)
    st_inf.w .= 0.0
    old_inf = Titan.Residuals.build_old_stage(st_inf, cfg)
    sc_inf  = Titan.Residuals.compute_scales(st_inf, cfg)
    R_inf   = zeros(3 * L.neqn)
    δ0      = zeros(3 * L.neqn)
    sink_inf = Dict{Symbol,Any}()
    Titan.Residuals.residual!(R_inf, δ0, st_inf, old_inf, sc_inf, cfg, bc, L, 1.0e3, 1.0; diag_out = sink_inf)
    @test sink_inf[:sup_if][2] < 0.0
    @test sink_inf[:F_tdc][2] > 0.0
    @test R_inf[L.neqn + L.iw] == 0.0

    # Smooth C∞ differentiability across transonic velocity perturbation
    f_u(du) = begin
        δ = zeros(typeof(du), 3 * L.neqn)
        δ[L.neqn + L.iu] = du
        R = zeros(typeof(du), 3 * L.neqn)
        F_out = zeros(typeof(du), 3)
        Titan.Residuals.residual!(R, δ, st_inf, old_inf, sc_inf, cfg, bc, L, 1.0e3, 1.0; tdc_F_out = F_out)
        F_out[2]
    end
    ad_du = ForwardDiff.derivative(f_u, 0.0)
    fd_du = (f_u(1.0e-6) - f_u(-1.0e-6)) / 2.0e-6
    @test isapprox(ad_du, fd_du; rtol = 1.0e-9)

    # 2. Deep hydrostatic convective core (Pe_rad >> 1, u = 0, inward ΔP > 0, superadiabatic ΔT):
    #    retains full radiation-trapped buoyancy (sup_if > 0, F_tdc(w=0) < 0).
    st_core = Titan.State.SimState(2, cfg)
    st_core.r .= (5.0e10, 1.0e11, 1.5e11)
    st_core.rho .= (20.0, 14.0)
    st_core.T .= (1.3e8, 1.0e8)
    dV1 = (4π / 3) * (st_core.r[2]^3 - st_core.r[1]^3)
    dV2 = (4π / 3) * (st_core.r[3]^3 - st_core.r[2]^3)
    st_core.m .= (1.0e35, 1.0e35 + st_core.rho[1] * dV1, 1.0e35 + st_core.rho[1] * dV1 + st_core.rho[2] * dV2)
    st_core.E[1, :] .= Titan.Constants.A_RAD .* (st_core.T .^ 4)
    old_core = Titan.Residuals.build_old_stage(st_core, cfg)
    sc_core  = Titan.Residuals.compute_scales(st_core, cfg)
    R_core   = zeros(3 * L.neqn)
    sink_core = Dict{Symbol,Any}()
    Titan.Residuals.residual!(R_core, δ0, st_core, old_core, sc_core, cfg, bc, L, 1.0e3, 1.0; diag_out = sink_core)
    @test sink_core[:sup_if][2] > 0.0
    @test sink_core[:F_tdc][2] < 0.0
end
end
