# Repeat the corrected radiation trial at identical clocks with the
# pinned tracer arithmetic alone or with a constant energy reference.
include("trial_hot_polish.jl")
include("isotope_arithmetic.jl")

@assert Base.isprecompiled(Base.PkgId(Titan))
@assert BLAS.get_num_threads()==Threads.nthreads()==1 && length(ARGS)==5
mode,lit,root,samples,out = ARGS
@assert mode in ("factored","paired")
start,cfg = Titan.load_checkpoint(joinpath(samples,"initial.h5"))
@assert start.step==855 && cfg.radiation.compensated_exchange && cfg.hydro.compensated_density
@assert cfg.microphysics.include_deuterium && cfg.microphysics.include_nucnet
@assert cfg.microphysics.kinetics==:primordial_coupled && cfg.microphysics.eos==:free_energy
@assert cfg.hydro.gravity==:newtonian && cfg.mesh.mode==:eulerian
mode=="paired" && define_reference(;install=true)
install_factored()
install_probe(;apply=true)
Base.invokelatest(trial_run,lit,root,samples,out;levels=(1,4,16))
