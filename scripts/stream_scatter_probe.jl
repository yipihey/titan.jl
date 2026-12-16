# Load before stream_mixed_probe.jl. Vary only the number of iterations
# of the existing elastic-scattering source. Never advance a reference run.
@assert basename(PROGRAM_FILE)=="stream_mixed_probe.jl"
const ir_passes=parse(Int,popfirst!(ARGS))
@assert ir_passes>=2

function transport!(s,Eguess,bath,dt::Float64,theta,chi,q,scatter,sink)
    source=copy(q)
    out,p=invoke(transport!,NTuple{9,Any},s,Eguess,bath,dt,theta,chi,q,scatter,sink)
    old=theta==0.5 ? s.old : s.midpoint
    input=isnothing(sink) ? s.prepared.input : old
    h=C_LIGHT*(theta==0.5 ? dt*(1+B_BDF) : dt)
    for pass in 3:ir_passes
        # The material and incoming profile are fixed during the source
        # iteration. Keep AD through each sweep for the Newton product.
        first=copy(out.average)
        for k in eachindex(q)
            q[k]=source[k]+scatter[k]*(first[k]-(Eguess[k]-bath))
        end
        CT.advance!(out,input,s.geometry.disk,chi,q,h,bath;pressure=p,projection=Val(:moment))
        if !isnothing(sink)
            sink[:characteristics]=merge(sink[:characteristics],(;first))
        end
    end
    out,p
end

function record!(dir::String,st,stage,before,L,r,s,measured,nlinear::Int,cfg,bc)
    invoke(record!,Tuple{String,Vararg{Any,10}},dir,st,stage,before,L,r,s,measured,nlinear,cfg,bc)
    Experiment.append_row(joinpath(dirname(dir),"passes.csv"),
        (;step=st.step,passes=ir_passes,observer=Experiment.digest(@__FILE__)))
end
