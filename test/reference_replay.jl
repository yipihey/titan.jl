# Process-local reference test. Checkpoints from this calculation are
# diagnostics only. Their config cannot identify the modified EOS code.
include("envelope_energy.jl")
include("fixed_reference.jl")
@assert Base.isprecompiled(Base.PkgId(Titan))
lit,root,out=ARGS
cfg=Titan.load_config(joinpath(root,"config.toml"))
@assert cfg.microphysics.kinetics==:primordial_coupled && cfg.microphysics.eos==:free_energy
@assert cfg.microphysics.include_deuterium && cfg.microphysics.include_nucnet
@assert cfg.hydro.gravity==:newtonian && cfg.mesh.mode==:eulerian
define_reference(;install=true)
Base.invokelatest(refine_window,lit,root,out,244,245,45,[8];control=false,
                  radiation_budget=true,observe_step=record_gas)
