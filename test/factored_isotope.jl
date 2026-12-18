# Process-local test of the same nuclear species balance in different
# arithmetic. Keep the mass residual, mixing and reaction terms intact.
include("envelope_energy.jl")
include("isotope_arithmetic.jl")

if abspath(PROGRAM_FILE)==(@__FILE__)
    @assert Base.isprecompiled(Base.PkgId(Titan))
    arm,lit,root,out=ARGS
    @assert arm in ("factored","both")
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    @assert cfg.microphysics.kinetics==:primordial_coupled && cfg.microphysics.eos==:free_energy
    @assert cfg.microphysics.include_deuterium && cfg.microphysics.include_nucnet
    @assert cfg.hydro.gravity==:newtonian && cfg.mesh.mode==:eulerian
    arm=="both" && define_reference(;install=true)
    install_factored()
    Base.invokelatest(refine_window,lit,root,out,244,245,45,[8];control=false,
                      radiation_budget=true,observe_step=record_gas)
end
