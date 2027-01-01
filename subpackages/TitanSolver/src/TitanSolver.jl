"""
TitanSolver — Layer 3 implicit radiation-hydrodynamics solver package for Titan.jl v2:
coupled ALE/Eulerian/Lagrangian residual assembly, matrix-free Newton-Krylov + 5-color
block-pentadiagonal preconditioner, TR-BDF2 adaptive step integrator, global energy ledger,
and driver loop.
"""
module TitanSolver

using PrecompileTools
import TitanBase: Constants, Config, Composition, State, IO,
                  MeshMotion, Gravity, BezierVEF, TimeRays, MultigroupRad
import TitanMicrophysics: DualIFT, FermiDirac, FreeEnergyEOS, LteCache,
                          NucNet, Neutrinos, HighTOpacity, AtomicData, LyaPressure,
                          ModelAtom, H2Levels, H2Lines, PrimordialNet, CollisionInduced,
                          MultigroupOpacity, TDC, LinearResponse, Mixing
import TitanHydro: Residuals

include("../../../src/solver/BlockSolver.jl")
include("../../../src/solver/NewtonKrylov.jl")
include("../../../src/solver/Trbdf2.jl")
include("../../../src/hydro/EnergyLedger.jl")
include("../../../src/solver/Driver.jl")

export BlockSolver, NewtonKrylov, Trbdf2, EnergyLedger, Driver

@setup_workload begin
    hc = Constants.H_PLANCK * Constants.C_LIGHT
    e_cm = (0.0, 118.49, 354.37, 705.52)
    g_lv = (1.0, 9.0, 5.0, 21.0)
    lvs = [H2Levels.H2Level(i, 0, i - 1, e_cm[i], e_cm[i] * hc, g_lv[i], isodd(i - 1)) for i in 1:4]
    idx_m = zeros(Int, 1, 4)
    for i in 1:4; idx_m[1, i] = i; end
    mk_tr(u, l, A) = begin
        ΔE = lvs[u].E_erg - lvs[l].E_erg
        ν  = ΔE / Constants.H_PLANCK
        B  = Constants.C_LIGHT^2 * A / (2.0 * Constants.H_PLANCK * ν^3)
        H2Levels.H2Transition(u, l, A, ν, ΔE, B, (lvs[u].g / lvs[l].g) * B)
    end
    h2_mod = H2Levels.H2Model(lvs, [mk_tr(3, 1, 2.94e-11), mk_tr(4, 2, 4.76e-10)], idx_m, [2, 4], [1, 3])
    ctab = H2Levels.H2CollisionTable([100.0, 10000.0], [(3, 1), (4, 2)], fill(1.0e-11, 2, 2))
    sha_pre = repeat("0", 64)
    h2_tabs = H2Levels.H2Tables(h2_mod, (H = ctab, He = ctab, Hp = ctab, H2o = ctab, H2p = ctab), sha_pre)
    cfg_pre = Config.TitanConfig(
        mesh = Config.MeshConfig(geometry = :spherical, mode = :eulerian, regular_centre = true, outer_bc = :infall),
        hydro = Config.HydroConfig(gravity = :tov_1pn, compensated_density = true, balanced_isotope_flux = true),
        radiation = Config.RadiationConfig(closure = :vef, outer_bc = :cmb, t_cmb = 300.0,
                                           transient_ir = true, compensated_exchange = true,
                                           reconstruct_ir = true, matched_ir = true),
        microphysics = Config.MicrophysicsConfig(include_h2_ali = true, h2_tables_sha256 = sha_pre,
                                                 h2_spectrum = :dunham),
        convection = Config.ConvectionConfig(enabled = true),
        solver = Config.SolverConfig(integrator = :trbdf2, max_steps = 1, dt_init = 1.0,
                                     max_retries = 1, newton_max_iter = 2, gmres_max_iter = 4,
                                     h2_iteration = :midpoint_secant, h2_local_start = true,
                                     h2_precond_reuse = true, correct_thermal_groups = true,
                                     compensated_atomic_lines = true, precond_lw = true),
    )
    @compile_workload begin
        ps = BlockSolver.PentaSolver(4, 4)
        E5 = ntuple(_ -> zeros(Float64, 4, 4, 4), 5)
        for k in 1:4, i in 1:4
            E5[3][i, i, k] = 2.0
        end
        BlockSolver.factorize!(ps, E5)
        rhs = ones(Float64, 16)
        sol = zeros(Float64, 16)
        BlockSolver.solve!(sol, ps, rhs)

        Config.validate_config(cfg_pre)
        halo_pre = Gravity.ExternalHalo([1.0e17, 1.0e18], [1.0e-20, 1.0e-22])
        st_p = State.SimState(3, cfg_pre; nh2lev = 4)
        st_p.r .= [0.0, 1.0e14, 2.0e14, 3.0e14]
        st_p.rho .= [1.2e-15, 1.0e-15, 8.0e-16]
        st_p.T .= [340.0, 315.0, 300.0]
        for k in 1:3
            st_p.m[k + 1] = st_p.m[k] + (4.0 * π / 3.0) * (st_p.r[k + 1]^3 - st_p.r[k]^3) * st_p.rho[k]
        end
        b_cmb = zeros(Float64, 6)
        MultigroupRad.planck_group_fracs!(b_cmb, 300.0, 6, cfg_pre.radiation.edges_ev)
        for k in 1:3
            for g in 1:6
                st_p.E[g, k] = Constants.A_RAD * 300.0^4 * b_cmb[g]
            end
            st_p.x_chem[:, k] .= (1.0e-5, 1.0e-3, 1.0e-12, 1.0e-16, 1.0e-5, 1.0e-6)
        end
        bc_p = Residuals.BoundarySpec(inner_kind = :wall, outer_kind = :inflow, u_outer = 0.0,
                                      rho_outer = 8.0e-16, T_outer = 300.0,
                                      rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = 300.0,
                                      ext_halo = halo_pre)
        L_p = Residuals.EqLayout(cfg_pre)
        nk_p = NewtonKrylov.NKWorkspace(L_p.neqn, 4; max_gmres = cfg_pre.solver.gmres_max_iter)
        h2_p = Trbdf2.H2Coupling(h2_tabs, 3)
        Trbdf2.initialize_h2!(st_p, cfg_pre, bc_p, h2_p)
        st_p.dt_next = 1.0
        Trbdf2.advance_step!(st_p, nk_p, cfg_pre, bc_p, L_p; lines = h2_p)

        NewtonKrylov.NCAUCHY_TOTAL[] = 0
        foreach(empty!, Residuals._SLOT_RESID_WS)
        foreach(empty!, Residuals._SLOT_KEY_BUF)
        foreach(empty!, Residuals._SLOT_EX_BUF)
        foreach(empty!, Residuals._SLOT_INS_BUF)
        foreach(empty!, Residuals._SLOT_WROSS_BUF)
        foreach(empty!, LinearResponse._SLOT_LR_WS)
        foreach(empty!, LinearResponse._SLOT_LR_CC_WS)
        foreach(empty!, LinearResponse._SLOT_LR_VBUF)
        ModelAtom.clear_tcache!()
        fill!(ModelAtom._SLOT_PLU, nothing)
        foreach(empty!, ModelAtom._SLOT_ATOM_WS)
        foreach(empty!, ModelAtom._SLOT_TRIP_RAD_WS)
        foreach(empty!, ModelAtom._SLOT_CR_SUM_RING)
        foreach(empty!, MultigroupOpacity._SLOT_OPAC_SH_WS)
        fill!(MultigroupOpacity._SLOT_OPF64, nothing)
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
