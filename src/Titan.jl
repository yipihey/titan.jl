"""
Titan.jl v2 — 1D Implicit Spherical/Planar Multigroup Radiation-Hydrodynamics
with Unified Free-Energy Thermodynamics, Non-LTE Primordial Microphysics,
Time-Dependent Convection, and Nuclear Burning.
"""
module Titan

using PrecompileTools

include("Constants.jl")
include("Config.jl")
include("Composition.jl")
include("State.jl")
include("IO.jl")
include("solver/BlockSolver.jl")
include("hydro/MeshMotion.jl")
include("hydro/Gravity.jl")
include("radiation/BezierVEF.jl")
include("radiation/TimeRays.jl")
include("radiation/MultigroupRad.jl")
include("eos/DualIFT.jl")
include("eos/FermiDirac.jl")
include("eos/FreeEnergyEOS.jl")
include("eos/LteCache.jl")
include("kinetics/NucNet.jl")
include("kinetics/Neutrinos.jl")
include("opacity/HighTOpacity.jl")
include("opacity/AtomicData.jl")
include("opacity/LyaPressure.jl")
include("kinetics/ModelAtom.jl")
include("kinetics/H2Levels.jl")
include("kinetics/H2Lines.jl")
include("kinetics/PrimordialNet.jl")
include("opacity/CollisionInduced.jl")
include("opacity/MultigroupOpacity.jl")
include("convection/TDC.jl")
include("convection/LinearResponse.jl")
include("convection/Mixing.jl")
include("hydro/Residuals.jl")
include("solver/NewtonKrylov.jl")
include("solver/Trbdf2.jl")
include("hydro/EnergyLedger.jl")
include("solver/Driver.jl")
include("experiments/ABN02.jl")
include("diagnostics/StellarDiagnostics.jl")
include("diagnostics/ExplorerFrame.jl")

using .Constants
using .Config
using .State
using .IO
using .BlockSolver
using .MeshMotion
using .Gravity
using .BezierVEF
using .MultigroupRad
using .FermiDirac
using .FreeEnergyEOS
using .LteCache
using .NucNet
using .Neutrinos
using .HighTOpacity
using .AtomicData
using .LyaPressure
using .ModelAtom
using .H2Levels
using .H2Lines
using .PrimordialNet
using .MultigroupOpacity
using .TDC
using .LinearResponse
using .Mixing
using .Residuals
using .EnergyLedger
using .NewtonKrylov
using .Trbdf2
using .Driver
using .ExplorerFrame

export Constants, Config, State, IO, BlockSolver, MeshMotion, Gravity,
       BezierVEF, MultigroupRad, FermiDirac, FreeEnergyEOS, LteCache,
       NucNet, Neutrinos, HighTOpacity, AtomicData, LyaPressure,
       ModelAtom, H2Levels, H2Lines, PrimordialNet, MultigroupOpacity,
       TDC, LinearResponse, Mixing,
       Residuals, EnergyLedger, NewtonKrylov, Trbdf2, Driver, ExplorerFrame
export TitanConfig, MeshConfig, HydroConfig, RadiationConfig, MicrophysicsConfig,
       ConvectionConfig, SolverConfig, OutputConfig,
       validate_config, load_config, save_config, config_to_toml, config_from_toml
export StepControllerState, SimState, SimWorkspace, n_coupled_species, n_unknowns_per_zone
export save_checkpoint, load_checkpoint
export BoundarySpec, EqLayout, NewtonScales, OldStageData, build_old_stage, residual!,
       eval_eos, eval_opacity
export ExternalHalo, halo_mass, halo_potential
export energy_snapshot, check_step_energy
export NKWorkspace, newton_solve!, nkcheck, advance_step!, run!

@setup_workload begin
    cfg1 = TitanConfig(
        mesh         = MeshConfig(geometry = :planar, mode = :lagrangian, regular_centre = false),
        hydro        = HydroConfig(gravity = :none),
        radiation    = RadiationConfig(enabled = true, ngroups = 1, edges_ev = Float64[]),
        microphysics = MicrophysicsConfig(eos = :ideal, opacity = :constant, kinetics = :none,
                                          include_deuterium = false, include_h2_ali = false,
                                          include_nucnet = false, include_neutrinos = false),
        convection   = ConvectionConfig(enabled = false),
        solver       = SolverConfig(integrator = :be, max_steps = 1, dt_init = 1e-3),
    )
    cfg_abn = TitanConfig(
        mesh         = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true, outer_bc = :constant_p),
        microphysics = MicrophysicsConfig(include_nucnet = false, include_neutrinos = false),
        convection   = ConvectionConfig(enabled = false),
        solver       = SolverConfig(integrator = :trbdf2, max_steps = 1, dt_init = 1.0e3,
                                    newton_tol = 1.0e-10, newton_max_iter = 2, gmres_max_iter = 4),
    )
    cfg_full = TitanConfig(
        mesh         = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true, outer_bc = :constant_p),
        solver       = SolverConfig(integrator = :trbdf2, max_steps = 1, dt_init = 1.0e3,
                                    newton_tol = 1.0e-10, newton_max_iter = 2, gmres_max_iter = 4),
    )
    @compile_workload begin
        validate_config(cfg1)
        st = SimState(6, cfg1)
        st.r .= collect(range(0.0, 1.0; length = 7))
        st.rho .= 1.0
        st.T .= 100.0
        st.m .= [0.0; cumsum(st.rho .* diff(st.r))]
        st.E .= Constants.A_RAD * 100.0^4
        bc = BoundarySpec(inner_kind = :wall, outer_kind = :wall, rad_inner = :reflect, rad_outer = :reflect)
        L = EqLayout(cfg1)
        nk = NKWorkspace(L.neqn, st.nz + 1; max_gmres = 10)
        advance_step!(st, nk, cfg1, bc, L)

        halo_pre = ExternalHalo([1.0e17, 1.0e18], [1.0e-20, 1.0e-22])
        b_cmb = zeros(Float64, 6)
        for cfg_p in (cfg_abn, cfg_full)
            validate_config(cfg_p)
            stp = SimState(4, cfg_p)
            stp.r .= [0.0, 1.0e16, 2.0e16, 3.0e16, 4.0e16]
            stp.rho .= [2.0e-15, 1.0e-15, 8.0e-16, 6.4e-16]
            stp.T .= [600.0, 300.0, 295.0, 290.0]
            stp.m[1] = 0.0
            for k in 1:4
                stp.m[k + 1] = stp.m[k] + (4.0 * π / 3.0) * (stp.r[k + 1]^3 - stp.r[k]^3) * stp.rho[k]
            end
            MultigroupRad.planck_group_fracs!(b_cmb, cfg_p.radiation.t_cmb, 6, cfg_p.radiation.edges_ev)
            for k in 1:4
                for g in 1:6
                    stp.E[g, k] = max(Constants.A_RAD * cfg_p.radiation.t_cmb^4 * b_cmb[g], 1.0e-35)
                end
                stp.x_chem[1, k] = 1.0e-4
                stp.x_chem[2, k] = 1.0e-3
                stp.x_chem[3, k] = 1.0e-10
                stp.x_chem[4, k] = 1.0e-14
                stp.x_chem[5, k] = 1.0e-4
                stp.x_chem[6, k] = 1.0e-5
            end
            Yn4 = stp.nnuc > 0 ? view(stp.Y_nuc, :, 4) : nothing
            p_out = eval_eos(stp.rho[4], stp.T[4], cfg_p; x_chem = view(stp.x_chem, :, 4), Y_nuc = Yn4)[1]
            bcp = BoundarySpec(inner_kind = :wall, outer_kind = :constant_p, p_outer = p_out,
                               rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = cfg_p.radiation.t_cmb,
                               ext_halo = halo_pre)
            Lp = EqLayout(cfg_p)
            nkp = NKWorkspace(Lp.neqn, stp.nz + 1; max_gmres = 4)
            advance_step!(stp, nkp, cfg_p, bcp, Lp)
        end

        # Release transient slot scratch & runtime file table caches so they are not serialized into pkgimage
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

end # module Titan
