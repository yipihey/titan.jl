include("finite_ion_pulse.jl")
include(joinpath(dirname(Base.active_project()),"scripts/primordial_trbdf2.jl"))
import .PrimordialTR as TR
using Titan.Trbdf2: GAMMA
using LinearAlgebra: BLAS

function stage_fields(part)
    r=part.result
    check=flux_error(part.trial,part.prior,r)
    old=part.trial.d
    dt=part.trial.interval[1]
    a,b=BigFloat.(r.gross.He1)
    c,d=BigFloat.(r.gross.He2)
    i,j=BigFloat(r.d.nHep)/dt,BigFloat(r.d.nHepp)/dt
    io,jo=BigFloat(old.nHep)/dt,BigFloat(old.nHepp)/dt
    he1=Float64(abs(i-io-a+b+c-d)/(i+abs(io)+a+b+c+d))
    he2=Float64(abs(j-jo-c+d)/(j+abs(jo)+c+d))
    densities=NamedTuple{TR.SPECIES}(Tuple(part.z))
    (;r.iter,r.trials,r.corrections,defect=maximum(abs,r.defects),check...,he1,he2,densities...)
end

function stage_record(path,key,phase,part)
    Experiment.append_row(joinpath(path,"stages.csv"),(;key...,phase,stage_fields(part)...))
end

function sequence(path,source,mode,N)
    (;x,d,prior,dt,cols,change)=source
    state=TR.inventory(d,prior)
    function field(t)
        E=copy(x.E)
        if mode===:lw
            E[3]=source.pulse_lw
        elseif mode===:optical
            E[2]+=change
        elseif mode===:flash
            E[3]+=change*16*(t*(1-t))^2
        elseif mode!==:weak
            error("Unknown test field")
        end
        E
    end
    for step in 1:N
        key=(;mode,N,step)
        a=field((step-1)/N)
        b=field((step-1+GAMMA)/N)
        c=field(step/N)
        y=merge(x,(;E=a,interval=(dt/N,x.interval[2:3]...)))
        attempt=TR.attempt(y,cols,state,b,c)
        isnothing(attempt.failure) || throw(attempt.failure)
        (;tr,internal,history,bdf)=attempt
        stage_record(path,key,:midpoint,tr)
        Experiment.append_row(joinpath(path,"internal.csv"),(;key...,accepted=bdf!==nothing,
            NamedTuple{TR.SPECIES}(Tuple(internal))...))
        isnothing(bdf) && return
        stage_record(path,key,:endpoint,bdf)
        state=bdf.z
    end
end

function trial(path)
    @assert !ispath(path) && BLAS.get_num_threads()==Threads.nthreads()==1
    mkdir(path)
    source=illumination_input(path)
    for mode in (:weak,:lw,:optical,:flash), N in (1,2,4,8,16,32,64,128,256)
        println(mode," ",N)
        sequence(path,source,mode,N)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && trial(only(ARGS))
