"""
TitanSolver — Layer 3 implicit radiation-hydrodynamics solver package for Titan.jl v2:
coupled ALE/Eulerian/Lagrangian residual assembly, matrix-free Newton-Krylov + 5-color
block-pentadiagonal preconditioner, TR-BDF2 adaptive step integrator, global energy ledger,
and driver loop.
"""
module TitanSolver

using PrecompileTools
import TitanBase: Constants, Config, Composition, State, IO,
                  BlockSolver, MeshMotion, Gravity, BezierVEF, TimeRays, MultigroupRad
import TitanMicrophysics: DualIFT, FermiDirac, FreeEnergyEOS, LteCache,
                          NucNet, Neutrinos, HighTOpacity, AtomicData, LyaPressure,
                          ModelAtom, H2Levels, H2Lines, PrimordialNet, CollisionInduced,
                          MultigroupOpacity, TDC, LinearResponse, Mixing
import TitanHydro: Residuals

include("../../../src/solver/NewtonKrylov.jl")
include("../../../src/solver/Trbdf2.jl")
include("../../../src/hydro/EnergyLedger.jl")
include("../../../src/solver/Driver.jl")

export NewtonKrylov, Trbdf2, EnergyLedger, Driver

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
        solver = Config.SolverConfig(integrator = :trbdf2, max_steps = 1, dt_init = 1.0e3,
                                     newton_tol = 1.0e-10, newton_max_iter = 1, gmres_max_iter = 2),
    )
    @compile_workload begin
        Config.validate_config(cfg1)
        st = State.SimState(4, cfg1)
        st.r .= collect(range(0.0, 1.0; length = 5))
        st.rho .= 1.0
        st.T .= 100.0
        st.m .= [0.0; cumsum(st.rho .* diff(st.r))]
        st.E .= Constants.A_RAD * 100.0^4
        bc = Residuals.BoundarySpec(inner_kind = :wall, outer_kind = :wall, rad_inner = :reflect, rad_outer = :reflect)
        L = Residuals.EqLayout(cfg1)
        nk = NewtonKrylov.NKWorkspace(L.neqn, st.nz + 1; max_gmres = 4)
        Trbdf2.advance_step!(st, nk, cfg1, bc, L)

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
            stp.x_chem[1, k] = 1.0e-4
            stp.x_chem[2, k] = 1.0e-3
            stp.x_chem[3, k] = 1.0e-10
            stp.x_chem[4, k] = 1.0e-14
            stp.x_chem[5, k] = 1.0e-4
            stp.x_chem[6, k] = 1.0e-5
        end
        Yn3 = view(stp.Y_nuc, :, 3)
        p_out = Residuals.eval_eos(stp.rho[3], stp.T[3], cfg_full; x_chem = view(stp.x_chem, :, 3), Y_nuc = Yn3)[1]
        bcp = Residuals.BoundarySpec(inner_kind = :wall, outer_kind = :constant_p, p_outer = p_out,
                                     rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = cfg_full.radiation.t_cmb,
                                     ext_halo = halo_pre)
        Lp = Residuals.EqLayout(cfg_full)
        nkp = NewtonKrylov.NKWorkspace(Lp.neqn, stp.nz + 1; max_gmres = 2)
        Trbdf2.advance_step!(stp, nkp, cfg_full, bcp, Lp)

        # Release transient slot scratch & runtime caches before pkgimage serialization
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

end # module TitanSolver
