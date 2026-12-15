# Load with julia -L scripts/stream_energy_observer.jl scripts/cloud_stream_observe.jl ...
# Only observe completed TR-BDF2 steps. Forward the regular writer unchanged.
using SHA
const energy_observer = bytes2hex(sha256(read(@__FILE__)))

function energy_rows!(f,st,L,stage,cfg)
    # The snapshot evaluates its own LTE row mask at this stage. In
    # thermalized cells the temperature equation already contains the
    # continuum energy equations. Retain the mask and raw powers.
    mask=Titan.Residuals.compute_scales(st,cfg;dt=stage.dt).rad_therm
    row(k,j)=stage.rows[(k-1)*L.neqn+j]
    temperature=[row(k,L.it) for k in 1:st.nz]
    continuum=[row(k,idx_E(L,g)) for g in 1:L.ng,k in 1:st.nz]
    @assert all(isfinite,temperature) && all(isfinite,continuum)
    f["combined"]=UInt8.(mask)
    f["temperature"]=temperature
    f["continuum"]=continuum
end

function record!(dir::String,st,stage,before,L,r,s,measured,nlinear::Int,cfg,bc)
    @assert recorder==Experiment.digest(joinpath(@__DIR__,"cloud_stream_observe.jl"))
    @assert Experiment.digest(@__FILE__)==energy_observer
    invoke(record!,Tuple{String,Vararg{Any,10}},dir,st,stage,before,L,r,s,measured,nlinear,cfg,bc)
    a,b=s.stages
    @assert a.dt==GAMMA*st.dt && b.dt==C2*st.dt
    lines=(;midpoint_rows=a.rows,endpoint_rows=b.rows)
    rad=Experiment.radiation_budget(st,L,lines,r)
    path=joinpath(dir,"rows-$(st.step).h5")
    h5open(path,"w") do file
        energy_rows!(create_group(file,"tr"),stage,L,a,cfg)
        energy_rows!(create_group(file,"bdf"),st,L,b,cfg)
    end
    Experiment.append_row(joinpath(dir,"radiation_budget.csv"),rad)
    Experiment.append_row(joinpath(dir,"line_work.csv"),
        (;step=st.step,st.time,st.time_lo,st.dt,angular=angular_digest(s.endpoint),
          tr_held=r.h2.midpoint.held,tr_escape=r.h2.midpoint.escaped,
          bdf_held=r.h2.endpoint.held,bdf_escape=r.h2.endpoint.escaped,
          r.h2.held_erg,r.h2.escaped_erg,rows=Experiment.digest(path),energy_observer))
end
