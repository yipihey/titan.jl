"""
Titan.jl v2 — 1D Implicit Spherical/Planar Multigroup Radiation-Hydrodynamics
with Unified Free-Energy Thermodynamics, Non-LTE Primordial Microphysics,
Time-Dependent Convection, and Nuclear Burning.

Layered into workspace sub-packages (`TitanBase` -> `TitanMicrophysics` -> `TitanSolver` -> `Titan`)
for fast incremental precompilation while preserving the full `Titan` public and submodule API.
"""
module Titan

Base.Experimental.@optlevel 1

using PrecompileTools

import TitanBase: Constants, Config, Composition, State, IO,
                  BlockSolver, MeshMotion, Gravity, BezierVEF, TimeRays, MultigroupRad
import TitanMicrophysics: DualIFT, FermiDirac, FreeEnergyEOS, LteCache,
                          NucNet, Neutrinos, HighTOpacity, AtomicData, LyaPressure,
                          ModelAtom, H2Levels, H2Lines, PrimordialNet, CollisionInduced,
                          MultigroupOpacity, TDC, LinearResponse, Mixing
import TitanHydro: Residuals
import TitanSolver: NewtonKrylov, Trbdf2, EnergyLedger, Driver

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
    cfg_diag = TitanConfig()
    @compile_workload begin
        st_d = SimState(3, cfg_diag)
        st_d.r .= [0.0, 1.0e11, 2.0e11, 3.0e11]
        st_d.rho .= [1.0, 1.0e-3, 1.0e-6]
        st_d.T .= [1.0e7, 1.0e5, 5.0e3]
        for k in 1:3
            st_d.m[k + 1] = st_d.m[k] + (4.0 * π / 3.0) * (st_d.r[k + 1]^3 - st_d.r[k]^3) * st_d.rho[k]
        end
        StellarDiagnostics.surfaces(st_d, cfg_diag)
        StellarDiagnostics.core_MR(st_d, cfg_diag)
    end
end

end # module Titan
