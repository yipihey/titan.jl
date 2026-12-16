# Local temporal refinement of the largest discrepancies in electron,
# He⁺ and He²⁺ abundances and the largest production/deficit ratios.
include("ion_retry_seed.jl")

function split_step(path,key,x,cols,initial)
    (;N,method)=key
    dt=x.interval[1]/N
    y=merge(x,(interval=(dt,x.interval[2:3]...),))
    z=initial
    for i in 1:N
        if method==:be
            part=TR.stage(y,cols,z,z,dt,x.E,64eps();retry_from=z)
        else
            a=TR.attempt(y,cols,z,x.E,x.E;retry=true)
            if !isnothing(a.tr)
                stage_record(path,(;key...,i,a.tr.retried),:midpoint,a.tr)
                Experiment.append_row(joinpath(path,"internal.csv"),(;key...,i,
                    NamedTuple{TR.SPECIES}(Tuple(a.internal))...))
            end
            if isnothing(a.bdf)
                reason=isnothing(a.tr) ? :midpoint : isnothing(a.history) ? :nonpositive : :endpoint
                row=isnothing(a.failure) ? "" : a.failure.row
                Experiment.append_row(joinpath(path,"rejected.csv"),(;key...,i,reason,row))
                return
            end
            part=a.bdf
        end
        stage_record(path,(;key...,i,part.retried),:endpoint,part)
        z=part.z
    end
end

function substeps(series,path)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    mkdir(path)
    for (step,k) in ((234,1),(242,22),(246,22),(238,27),(281,23))
        x,cols=ion_inputs(series,step,k)
        initial=steady_ion_inventory(x)
        for N in 2 .^ (0:9), method in (:be,:tr)
            split_step(path,(;step,k,N,method),x,cols,initial)
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && substeps(ARGS...)
