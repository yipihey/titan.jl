include("ion_trbdf2.jl")
include("early_cloud_states.jl")

function steady_ion_inventory(x)
    (;T,d,E,b,pt)=x
    # Reconstruct both ion inventories at the original temperature,
    # H₂, H⁺, HD, deuterium and helium abundances and continuum.
    # Reserve half of the inventory tolerance for assembling the original
    # elemental totals and re-summing charge with the two molecular ions.
    fixed=MI.solve(T,d,E,b,pt;include_D=true,tol=32eps())
    TR.inventory(merge(d,(nH=fixed.h,ne=fixed.e)),fixed.ions)
end

function local_cell(x,cols,polish)
    initial=steady_ion_inventory(x)
    E=x.E
    attempt=TR.attempt(x,cols,initial,E,E;polish)
    (;initial,attempt)
end

function retry(path,key,x,cols,initial,N)
    z=initial
    for i in 1:N
        part=try
            TR.stage(x,cols,z,z,x.interval[1]/N,x.E,64eps())
        catch err
            err isa MI.NoConvergence || rethrow()
            Experiment.append_row(joinpath(path,"retry-failures.csv"),(;key...,N,i,err.reason,err.row,defect=err.error))
            return
        end
        stage_record(path,key,Symbol("be",N,"_",i),part)
        z=part.z
    end
end

function cloud(args;polish)
    path=last(args)
    mkdir(path)
    cols=(0.,0.,0.)
    early(args;last_step=292) do n,k,x,_
        d=x.d
        k==100 && (cols=(0.,0.,0.))
        outer=cols
        cols=cols .+ x.interval[3] .* (d.nH,d.nHe,d.nHep)
        key=(;step=n,k)
        if minimum(Cell.densities(d))<=0
            Experiment.append_row(joinpath(path,"failures.csv"),(;key...,phase=:initial,reason="nonpositive start",defect="",row=""))
            return
        end
        local result
        try
            result=local_cell(x,outer,polish)
        catch err
            reason=if err isa MI.NoConvergence
                err.reason
            elseif err isa MI.InvalidKineticScale
                "Invalid initial kinetic scales"
            elseif err isa ErrorException && err.msg=="Invalid molecular steady state"
                err.msg
            elseif err isa ArgumentError && err.msg=="Unbalanced initial inventory"
                err.msg
            else
                rethrow()
            end
            Experiment.append_row(joinpath(path,"failures.csv"),(;key...,phase=:setup,reason,defect="",row=""))
            return
        end
        (;initial,attempt)=result
        (;tr,internal,history,bdf)=attempt
        Experiment.append_row(joinpath(path,"initial.csv"),(;key...,x.T,d.nH_tot,d.nD_tot,d.nHe_tot,
            NamedTuple{TR.SPECIES}(Tuple(initial))...))
        if attempt.failure!==nothing
            phase=isnothing(tr) ? :midpoint : :endpoint
            Experiment.append_row(joinpath(path,"failures.csv"),(;key...,phase,attempt.failure.reason,defect=attempt.failure.error,attempt.failure.row))
        end
        if polish && isnothing(bdf)
            for N in (1,2,4)
                retry(path,key,x,outer,initial,N)
            end
        end
        isnothing(tr) && return
        stage_record(path,key,:midpoint,tr)
        Experiment.append_row(joinpath(path,"internal.csv"),(;key...,accepted=bdf!==nothing,
            NamedTuple{TR.SPECIES}(Tuple(internal))...))
        if bdf!==nothing
            stage_record(path,key,:endpoint,bdf)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    polish=first(ARGS)!="--ordinary"
    polish || popfirst!(ARGS)
    @assert length(ARGS)==4 && BLAS.get_num_threads()==Threads.nthreads()==1
    cloud(ARGS;polish)
end
