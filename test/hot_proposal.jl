# One timestep proposal, starting from the same unmodified checkpoint in
# every trial. Outputs are offline comparisons, never continuation inputs.
include("ir_cycle.jl")

function run_proposal(lit,root,out,step,options...)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    @assert !isempty(options) && allunique(options)
    base=load_config(joinpath(root,"config.toml"))
    @assert base.microphysics.h2_spectrum==:racppk
    mkdir(out)
    for name in options
        dir=joinpath(out,name)
        mode,n=split(name,"-")
        @assert mode in ("shape","constant")
        replay_cycle(lit,root,dir,String(mode),step,nothing;parts=parse(Int,n))
    end
end

@assert Base.isprecompiled(Base.PkgId(Titan))
@assert length(ARGS)>=5
install_error_trace()
Base.invokelatest(run_proposal,ARGS[1:3]...,parse(Int,ARGS[4]),ARGS[5:end]...)
