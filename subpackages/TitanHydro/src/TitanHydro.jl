"""
TitanHydro — Layer 3 coupled radiation-hydrodynamics residual assembly package for Titan.jl v2:
`Residuals.jl` (`Residuals`, `ZoneResponse`, `ResidualAssembly`, `IsotopeFlux`), precompiling
`residual!` across `Float64`, 1-lane `_NKJvDual`, and 25-lane `_NKBandDual` so solver-control
edits in `TitanSolver` (`NewtonKrylov`, `ActiveSet`, `Trbdf2`, `ErrorControl`, `TimestepLimits`,
`EnergyLedger`, `Driver`) recompile in seconds without rebuilding `Residuals` AD specializations.
"""
module TitanHydro

using ForwardDiff
using PrecompileTools
import TitanBase: Constants, Config, Composition, State, IO,
                  BlockSolver, MeshMotion, Gravity, BezierVEF, TimeRays, MultigroupRad
import TitanMicrophysics: DualIFT, FermiDirac, FreeEnergyEOS, LteCache,
                          NucNet, Neutrinos, HighTOpacity, AtomicData, LyaPressure,
                          ModelAtom, H2Levels, H2Lines, PrimordialNet, CollisionInduced,
                          MultigroupOpacity, TDC, LinearResponse, Mixing

include("../../../src/hydro/Residuals.jl")

export Residuals

@setup_workload begin
    cfg1 = Config.TitanConfig(
        mesh         = Config.MeshConfig(geometry = :planar, mode = :lagrangian, regular_centre = false),
        hydro        = Config.HydroConfig(gravity = :none),
        radiation    = Config.RadiationConfig(enabled = true, ngroups = 1, edges_ev = Float64[]),
        microphysics = Config.MicrophysicsConfig(eos = :ideal, opacity = :constant, kinetics = :none,
                                                 include_deuterium = false, include_h2_ali = false,
                                                 include_nucnet = false, include_neutrinos = false),
        convection   = Config.ConvectionConfig(enabled = false),
        solver       = Config.SolverConfig(integrator = :be, max_steps = 1, dt_init = 1e-3),
    )
    cfg_full = Config.TitanConfig(
        mesh   = Config.MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true, outer_bc = :constant_p),
        solver = Config.SolverConfig(integrator = :trbdf2, max_steps = 1, dt_init = 1.0e3),
    )
    zero_p1  = ForwardDiff.Partials((0.0,))
    unit_p1  = ForwardDiff.Partials((1.0,))
    zero_p25 = ForwardDiff.Partials(ntuple(_ -> 0.0, Val(Constants._BAND_CHUNK)))
    unit_p25 = ntuple(j -> ForwardDiff.Partials(ntuple(i -> i == j ? 1.0 : 0.0, Val(Constants._BAND_CHUNK))), Val(Constants._BAND_CHUNK))
    @compile_workload begin
        Config.validate_config(cfg1)
        st1 = State.SimState(3, cfg1)
        st1.r .= collect(range(0.0, 1.0; length = 4))
        st1.rho .= 1.0
        st1.T .= 100.0
        st1.m .= [0.0; cumsum(st1.rho .* diff(st1.r))]
        st1.E .= Constants.A_RAD * 100.0^4
        bc1 = Residuals.BoundarySpec(inner_kind = :wall, outer_kind = :wall, rad_inner = :reflect, rad_outer = :reflect)
        L1 = Residuals.EqLayout(cfg1)
        old1 = Residuals.build_old_stage(st1, cfg1)
        sc1 = Residuals.compute_scales(st1, cfg1)
        n1 = L1.neqn * (st1.nz + 1)
        R1_f = zeros(Float64, n1)
        Residuals.residual!(R1_f, zeros(Float64, n1), st1, old1, sc1, cfg1, bc1, L1, 1.0e-3, 1.0)
        R1_j = Vector{Constants._NKJvDual}(undef, n1)
        d1_j = [Constants._NKJvDual(0.0, i == 1 ? unit_p1 : zero_p1) for i in 1:n1]
        Residuals.residual!(R1_j, d1_j, st1, old1, sc1, cfg1, bc1, L1, 1.0e-3, 1.0; lresp_mode = 2)
        R1_b = Vector{Constants._NKBandDual}(undef, n1)
        F1_b = Vector{Constants._NKBandDual}(undef, st1.nz + 1)
        d1_b = [Constants._NKBandDual(0.0, i <= L1.neqn ? unit_p25[i] : zero_p25) for i in 1:n1]
        Residuals.residual!(R1_b, d1_b, st1, old1, sc1, cfg1, bc1, L1, 1.0e-3, 1.0;
                            freeze_nonlocal = true, lresp_mode = 1, tdc_F_out = F1_b)

        Config.validate_config(cfg_full)
        halo_pre = Gravity.ExternalHalo([1.0e17, 1.0e18], [1.0e-20, 1.0e-22])
        b_cmb = zeros(Float64, 6)
        stp = State.SimState(3, cfg_full)
        stp.r .= [0.0, 1.0e16, 2.0e16, 3.0e16]
        stp.rho .= [2.0e-15, 1.0e-15, 8.0e-16]
        stp.T .= [600.0, 300.0, 295.0]
        stp.m[1] = 0.0
        for k in 1:3
            stp.m[k + 1] = stp.m[k] + (4.0 * π / 3.0) * (stp.r[k + 1]^3 - stp.r[k]^3) * stp.rho[k]
        end
        MultigroupRad.planck_group_fracs!(b_cmb, cfg_full.radiation.t_cmb, 6, cfg_full.radiation.edges_ev)
        for k in 1:3
            for g in 1:6
                stp.E[g, k] = max(Constants.A_RAD * cfg_full.radiation.t_cmb^4 * b_cmb[g], 1.0e-35)
            end
            stp.x_chem[:, k] .= (1.0e-4, 1.0e-3, 1.0e-10, 1.0e-14, 1.0e-4, 1.0e-5)
        end
        p_out = Residuals.eval_eos(stp.rho[3], stp.T[3], cfg_full; x_chem = view(stp.x_chem, :, 3), Y_nuc = view(stp.Y_nuc, :, 3))[1]
        bcp = Residuals.BoundarySpec(inner_kind = :wall, outer_kind = :constant_p, p_outer = p_out,
                                     rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = cfg_full.radiation.t_cmb,
                                     ext_halo = halo_pre)
        Lp = Residuals.EqLayout(cfg_full)
        oldp = Residuals.build_old_stage(stp, cfg_full)
        scp = Residuals.compute_scales(stp, cfg_full)
        pre_p = Residuals.precomp_nuc_eos(stp, oldp, cfg_full, 0.5)
        np = Lp.neqn * (stp.nz + 1)
        Rp_f = zeros(Float64, np)
        Residuals.residual!(Rp_f, zeros(Float64, np), stp, oldp, scp, cfg_full, bcp, Lp, 1.0e3, 0.5; eos_nuc_pre = pre_p)
        Rp_j = Vector{Constants._NKJvDual}(undef, np)
        dp_j = [Constants._NKJvDual(0.0, unit_p1) for _ in 1:np]
        Residuals.residual!(Rp_j, dp_j, stp, oldp, scp, cfg_full, bcp, Lp, 1.0e3, 0.5; eos_nuc_pre = pre_p, lresp_mode = 2)
        Rp_b = Vector{Constants._NKBandDual}(undef, np)
        Fp_b = Vector{Constants._NKBandDual}(undef, stp.nz + 1)
        dp_b = [Constants._NKBandDual(0.0, unit_p25[mod1(i, Constants._BAND_CHUNK)]) for i in 1:np]
        Residuals.residual!(Rp_b, dp_b, stp, oldp, scp, cfg_full, bcp, Lp, 1.0e3, 0.5;
                            freeze_nonlocal = true, lresp_mode = 1, eos_nuc_pre = pre_p, tdc_F_out = Fp_b)

        foreach(empty!, Residuals._SLOT_RESID_WS)
        foreach(empty!, Residuals._SLOT_KEY_BUF)
        foreach(empty!, Residuals._SLOT_EX_BUF)
        foreach(empty!, Residuals._SLOT_INS_BUF)
        foreach(empty!, Residuals._SLOT_WROSS_BUF)
        foreach(empty!, LinearResponse._SLOT_LR_WS)
        foreach(empty!, LinearResponse._SLOT_LR_CC_WS)
        foreach(empty!, LinearResponse._SLOT_LR_VBUF)
        ModelAtom.clear_tcache!()
        foreach(empty!, ModelAtom._SLOT_ATOM_WS)
        foreach(empty!, ModelAtom._SLOT_TRIP_RAD_WS)
        foreach(empty!, ModelAtom._SLOT_CR_SUM_RING)
        foreach(empty!, MultigroupOpacity._SLOT_OPAC_SH_WS)
        foreach(empty!, FreeEnergyEOS._SLOT_METAL_LIST_RING)
        foreach(empty!, FreeEnergyEOS._SLOT_METAL_LIN5)
        FreeEnergyEOS._DEFAULT_METAL_SPLINE[] = nothing
        foreach(empty!, BezierVEF._SLOT_BEZIER_WS)
        for i in 1:Constants.TITAN_MAX_SLOTS
            FreeEnergyEOS._SLOT_METAL_MEMO[i] = FreeEnergyEOS._MetalFixedMemo()
            FreeEnergyEOS._SLOT_EOS_BASE_MEMO[i] = FreeEnergyEOS._EosBaseMemo()
            PrimordialNet._SLOT_EQK_MEMO[i] = PrimordialNet._EqkMemo()
        end
        empty!(HighTOpacity._TAB_CACHE)
        HighTOpacity._DEFAULT_STELLAR_TAB[] = nothing
    end
end

end # module TitanHydro
