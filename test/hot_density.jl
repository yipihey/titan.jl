# Fresh process per arithmetic arm. First require exact old-format
# replay, then add empty density remainders to the same initial data.
include("hot_envelope.jl")
function density_replay(mode,lit,data,out)
    mkdir(out)
    root = joinpath(data,"cloud")
    input = joinpath(data,"late","initial.h5")
    ref = joinpath(data,mode)
    control = joinpath(out,"control")
    run_arithmetic(lit,root,input,control)
    for n in (1,2,4)
        for i in 1:n
            file = joinpath(string(n),"trial-$(706+i).h5")
            @assert isequal(Titan.load_checkpoint(joinpath(ref,file)),Titan.load_checkpoint(joinpath(control,file)))
        end
        for f in ("radiation.csv","sequence.csv")
            @assert read(joinpath(ref,string(n),f))==read(joinpath(control,string(n),f))
        end
    end
    println("All controls exact for $mode")
    flush(stdout)
    start,cfg = Titan.load_checkpoint(input)
    @assert isempty(start.rho_lo)
    dict = Titan.Config.config_to_dict(cfg)
    dict["hydro"]["compensated_density"] = true
    enabled = Titan.Config.config_from_dict(dict)
    append!(start.rho_lo,zeros(start.nz))
    file = joinpath(out,"initial.h5")
    save_checkpoint(file,start,enabled)
    @assert isequal(Titan.load_checkpoint(file),(start,enabled))
    run_arithmetic(lit,root,file,joinpath(out,"trial"))
end

@assert Base.isprecompiled(Base.PkgId(Titan)) && Threads.nthreads()==BLAS.get_num_threads()==1
@assert length(ARGS)==4 && ARGS[1] in ("late","both","factored")
ARGS[1]=="both" && define_reference(;install=true)
ARGS[1]!="late" && install_factored()
Base.invokelatest(density_replay,ARGS...)
