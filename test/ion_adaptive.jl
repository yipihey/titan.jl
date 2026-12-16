# Rerun the difficult shells at the original cloud duration. Freeze
# all fields except abundances as in the uniform refinement experiment.
include("ion_retry_seed.jl")
include(joinpath(dirname(Base.active_project()),"scripts/local_substeps.jl"))
import .LocalSubsteps as LS

# Positive forward H₂ dissociation by electrons and gross recombination
# of H⁺, in cm⁻³ s⁻¹. Preserve both sides of the atomic balance.
function rates(T,stage)
    r=stage.result
    (;nH,nH2,nHe,ne)=r.d
    ke=last(Net.h2_kdiss_analytic(T,nH,nH2,nHe,ne))
    (;impact=ke*ne*nH2,ionization=r.gross.H[1],recombination=r.gross.H[2])
end

function record_interval(path,key,x,offset,width,a)
    label=(;key...,offset,width)
    stage_record(path,(;label...,rates(x.T,a.tr)...),:midpoint,a.tr)
    stage_record(path,(;label...,rates(x.T,a.bdf)...),:endpoint,a.bdf)
    Experiment.append_row(joinpath(path,"internal.csv"),(;label...,
        NamedTuple{TR.SPECIES}(Tuple(a.internal))...))
end

function prescribed(path,key,x,cols,z,N,power)
    for i in 1:N
        offset=((i-1)/N)^power
        width=(i/N)^power-offset
        dt=x.interval[1]*width
        y=merge(x,(interval=(dt,x.interval[2:3]...),))
        a=TR.attempt(y,cols,z,x.E,x.E;retry=true)
        if isnothing(a.bdf)
            reason=isnothing(a.tr) ? :midpoint : isnothing(a.history) ? :nonpositive : :endpoint
            bad=isnothing(a.internal) ? "" : join(TR.SPECIES[findall(<=(0.),a.internal)],"/")
            Experiment.append_row(joinpath(path,"rejected.csv"),(;key...,i,offset,width,reason,bad,
                row=isnothing(a.failure) ? "" : a.failure.row))
            return
        end
        record_interval(path,key,x,offset,width,a)
        z=a.bdf.z
    end
end

relative_error(_,a,b)=maximum(abs,(a-b)./b)

function probe_local(series,path;graded=false,relative=false)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    mkdir(path)
    for (step,k) in ((234,1),(242,22),(246,22),(238,27),(281,23))
        x,cols=ion_inputs(series,step,k)
        z=steady_ion_inventory(x)
        if graded
            for N in 2 .^ (6:12)
                prescribed(path,(;step,k,mode="q$N"),x,cols,z,N,2)
            end
            continue
        end
        if !relative
            for N in (512,2048)
                prescribed(path,(;step,k,mode=string(N)),x,cols,z,N,1)
            end
        end
        metric=relative ? relative_error : LS.inventory_error
        for tolerance in (relative ? (1.e-4,1.e-6) : (nothing,1.e-4,1.e-6,1.e-8))
            key=(;step,k,mode=relative ? "relative$tolerance" : string(tolerance))
            record=(t,w,a)->record_interval(path,key,x,t,w,a)
            r=LS.advance(x,cols,z;tolerance,maxdepth=precision(Float64),record,metric)
            (;attempts,failed,inaccurate,accepted,deepest)=r.work
            Experiment.append_row(joinpath(path,"work.csv"),(;key...,x.T,dt=x.interval[1],
                attempts,failed,inaccurate,accepted,deepest))
        end
    end
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    graded=first(ARGS)=="--graded"
    relative=first(ARGS)=="--relative"
    (graded || relative) && popfirst!(ARGS)
    probe_local(ARGS...;graded,relative)
end
