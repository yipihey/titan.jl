"""
Titan.jl v2 — 1D Implicit Spherical/Planar Multigroup Radiation-Hydrodynamics
with Unified Free-Energy Thermodynamics, Non-LTE Primordial Microphysics,
Time-Dependent Convection, and Nuclear Burning.
"""
module Titan

using PrecompileTools

include("Constants.jl")
include("Config.jl")
include("State.jl")
include("IO.jl")
include("solver/BlockSolver.jl")
include("hydro/MeshMotion.jl")
include("hydro/Gravity.jl")
include("radiation/BezierVEF.jl")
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
include("opacity/MultigroupOpacity.jl")
include("convection/TDC.jl")
include("convection/LinearResponse.jl")
include("convection/Mixing.jl")
include("hydro/Residuals.jl")
include("hydro/EnergyLedger.jl")
include("solver/NewtonKrylov.jl")
include("solver/Trbdf2.jl")
include("solver/Driver.jl")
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
    end
end

end # module Titan
