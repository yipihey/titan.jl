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

using .Constants
using .Config
using .State
using .IO

export Constants, Config, State, IO
export TitanConfig, MeshConfig, HydroConfig, RadiationConfig, MicrophysicsConfig,
       ConvectionConfig, SolverConfig, OutputConfig,
       validate_config, load_config, save_config, config_to_toml, config_from_toml
export StepControllerState, SimState, SimWorkspace, n_coupled_species, n_unknowns_per_zone
export save_checkpoint, load_checkpoint

@setup_workload begin
    cfg1 = TitanConfig(
        radiation    = RadiationConfig(enabled = true, ngroups = 1, edges_ev = Float64[]),
        microphysics = MicrophysicsConfig(eos = :ideal, opacity = :constant, kinetics = :none,
                                          include_deuterium = false, include_h2_ali = false,
                                          include_nucnet = false, include_neutrinos = false),
        convection   = ConvectionConfig(enabled = false),
    )
    cfg6 = TitanConfig()
    @compile_workload begin
        validate_config(cfg1)
        validate_config(cfg6)
        s1 = SimState(8, cfg1)
        s6 = SimState(8, cfg6; nnuc = 21, nh2lev = 63)
        ws1 = SimWorkspace(Float64, 8, 1)
        ws6 = SimWorkspace(Float64, 8, 6)
        _ = config_from_toml(config_to_toml(cfg6))
        copyto!(copy(s6), s6)
        _ = (s1, ws1, ws6)
    end
end

end # module Titan
