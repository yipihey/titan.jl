# Process-local thin-cloud experiment. The scalar history alone is
# insufficient to continue a trajectory. Only publish custom bundles.
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh Julia process")
include("refine_cloud_step.jl")
include("verified_cloud.jl")
include("ir_characteristics.jl")
import Titan.TimeRays as Rays
using Titan.Constants: C_LIGHT
using Titan.Residuals: _ir_coefficients!, idx_E
using ForwardDiff: value
using HDF5
const CT=Characteristics
const ASSEMBLY_SHA="d500000c65672243c8e7ca0d2ca4631f8f73311ecd67936f67097b4397bbba66"

mutable struct Stream
    geometry::Rays.Geometry
    old::CT.Field{Float64}
    midpoint::CT.Field{Float64}
    endpoint::CT.Field{Float64}
    prepared::CT.Exposure
    source::Union{Nothing,CT.Field{Float64}}
    calls::Int
    capacity::Int
    dt1::Float64
    stages::Vector{NamedTuple}
    scratch::IdDict{DataType,Any}
end
function Stream(r,capacity)
    capacity>=0 || throw(ArgumentError("Negative history capacity"))
    geo=Rays.geometry(r)
    g=geo.disk
    Stream(geo,CT.Field(g),CT.Field(g),CT.Field(g),CT.Exposure(g),nothing,0,capacity,NaN,NamedTuple[],IdDict{DataType,Any}())
end
const runtime=Ref{Stream}()

# Use the two positive TR-BDF2 quadrature intervals. The first
# angular endpoint corresponds to the extrapolated BDF old energy.
# Never extrapolate the directional intensities past that point.
function transport!(s,Eguess,bath,dt,θ,χ,q,scatter,sink)
    mid=θ==0.5
    (mid || θ==1 && isapprox(dt,s.dt1*(C2/GAMMA);rtol=4eps())) ||
        error("Only matched TR-BDF2 stages supported")
    h=C_LIGHT*(mid ? dt*(1+B_BDF) : dt)
    old=mid ? s.old : s.midpoint
    g=s.geometry.disk
    if isnothing(sink)
        if s.source!==old || s.prepared.h!=h
            CT.prepare!(s.prepared,old,h)
            s.source=old
        end
        input=s.prepared.input
    else
        input=old
    end
    T=eltype(q)
    # Keep Newton and AD scratch separate from the accepted fields.
    out=if isnothing(sink)
        scratch=get!(s.scratch,T) do
            CT.Field(g,T)
        end
        scratch::CT.Field{T}
    else
        CT.Field(g,T)
    end
    pressure=CT.Pressure(s.geometry,T)
    s.calls+=1
    # A second pass scatters the first pass's interval mean. Measure
    # the remaining elastic-scattering defect on each accepted stage.
    CT.advance!(out,input,g,χ,q,h,bath;projection=Val(:moment))
    first=copy(out.average)
    for k in eachindex(q)
        q[k]+=scatter[k]*(first[k]-(Eguess[k]-bath))
    end
    CT.advance!(out,input,g,χ,q,h,bath;pressure,projection=Val(:moment))
    if sink!==nothing
        sink[:characteristics]=(;out,h,χ,q,first,scatter,bath,dt,old,pressure)
    end
    out,pressure
end

# Override only this process's fixed-grid group 1 streaming closure.
function Titan.Residuals._ir_sweep!(w,stage::Rays.Stage,bc,bath,dt,θ,molecular,freeze,sink)
    !stage.snapshot && molecular || error("Expected transient group 1")
    χ=similar(w.dθ)
    q=similar(χ)
    _ir_coefficients!(χ,q,w,bc,bath,molecular)
    scatter=w.dθ.*view(w.sig_s_m,1,:)
    s=runtime[]
    if freeze
        out,p=transport!(s,value.(view(w.Eθ,1,:)),bath,dt,θ,value.(χ),value.(q),value.(scatter),nothing)
    else
        out,p=transport!(s,view(w.Eθ,1,:),bath,dt,θ,χ,q,scatter,sink)
    end
    for k in eachindex(q)
        E=bath+out.average[k]
        # Continuum absorption and the molecular j-alpha*c*E term
        # use the same mean in gas and radiation. The explicit line
        # field, opacities and gas reaction rates remain at stage state.
        w.Λ_line[1,k]-=C_LIGHT*w.mol_ir[k][2]*(E-w.Eθ[1,k])
        w.Eθ[1,k]=E
        w.f_edd[1,k]=(bath/3+p.average[k])/E
    end
    out.power_c
end

function Titan.Residuals._ir_history!(sink,stage::Rays.Stage,w,edge,adv,work,h)
    lab=[(w.Aθ[j]*(w.Fθ[1,j]+w.uθ[j]*edge)+adv[j]+work[j])/C_LIGHT for j in eachindex(adv)]
    sink[:lab]=lab
    sink[:depth]=maximum(2:length(w.dθ)) do j
        sum(k->w.dθ[k]*w.chi_m[1,k]*(w.rθ[k+1]-w.rθ[k]),j-1:j)/2
    end
end

# Project only for Titan's stage bookkeeping. Next sweeps always read
# the full characteristic profile, never these hemisphere means.
function project!(history,f)
    g=f.grid
    n=length(g.volume)
    start=1
    id=top=0
    fill!(history,0.)
    for j in 1:n
        top+=n-j+1
        for (d,order) in ((1,n:-1:j),(2,j:n)), k in order
            id+=1
            index=top-(n-k)
            point=CT.origin
            total=0.
            for t in start:f.ends[id]
                p=f.pieces[t]
                total+=CT.span(p.stop,point)*p.mean
                point=p.stop
            end
            start=f.ends[id]+1
            history[index,d]=total/g.length[index]
        end
    end
end

function Titan.Trbdf2._accept_ir!(st,old,sink::Dict{Symbol,Any},θ)
    s=runtime[]
    a=sink[:characteristics]
    out=a.out
    minimum(p->(a.bath+p.mean)-abs(p.half),out.pieces)>=0 || return false
    if θ==0.5
        empty!(s.stages)
        s.midpoint=out
        s.dt1=a.dt
    else
        resize!(s.stages,1)
        s.endpoint=out
    end
    s.source=nothing
    s.capacity>0 && CT.reduce_history!(out,s.capacity)
    project!(st.ir_history,out)
    if θ==0.5
        # BDF old history = (1+B)*stage - B*initial.
        st.ir_history .= (st.ir_history .+ B_BDF.*old.ir.old)./(1+B_BDF)
    end
    push!(s.stages,(;a...,lab=sink[:lab],depth=sink[:depth],rows=sink[:residual]))
    true
end

function record!(dir,st,stage,before,L,r,s,measured,nlinear,cfg,bc)
    n=st.step
    length(s.stages)==2 || error("Incomplete step")
    h5open(joinpath(dir,"step-$n.h5"),"w") do f
        for (i,a) in enumerate(s.stages)
            p=create_group(f,string(i))
            a.depth<=cfg.radiation.flux_tie_lo || error("Left the streaming regime")
            for name in (:lab,:χ,:q,:first,:scatter,:bath,:h,:depth)
                p[string(name)]=getproperty(a,name)
            end
            for name in (:energy,:power_c,:average)
                p[string(name)]=getproperty(a.out,name)
            end
            p["pieces"]=length(a.out.pieces)
            p["pressure"]=a.pressure.average
            p["stored"]=a.old.energy
            p["residual"]=[a.rows[(k-1)*L.neqn+idx_E(L,1)] for k in 1:st.nz]
            x=i==1 ? stage : st
            p["scalar"]=(x.E[1,:].-a.bath).+x.ir_lo
        end
        for name in (:T,:rho,:u,:w)
            f[string(name)]=getproperty(st,name)
        end
        f["xH2"]=st.x_chem[I_H2,:]
        f["r"]=st.r
        f["flux"]=st.F[1,:]
    end
    ledger=refinement_energy(before,stage,st,cfg,bc,r)
    balance=max(r.h2.midpoint.relative,r.h2.endpoint.relative,r.h2.midpoint.thermal,r.h2.endpoint.thermal)
    balance<=cfg.solver.h2_coupling_tol || error("Unclosed lines")
    row=(;step=n,st.time,st.time_lo,st.dt,r.niters,gmres=nlinear,r.err_est,s.calls,
         r.h2.escaped_erg,ledger.imbalance,balance)
    Experiment.append_row(joinpath(dir,"steps.csv"),row)
    Experiment.append_row(joinpath(dir,"cost.csv"),(;step=n,measured.time,compile=measured.compile_time,
        measured.bytes,rss=Sys.maxrss()))
    println(row)
    flush(stdout)
end

include("ir_stream_restart.jl")

function run_cloud(lit,root,pin,schedule,dir,capacity,ray_rows,stop,resume)
    Threads.nthreads()==1 || error("Use one thread")
    verify_cloud_inputs(root,pin,0,23)
    for (file,digest) in (("hydro/ResidualAssembly.jl",ASSEMBLY_SHA),
                         ("solver/H2Coupling.jl","c41d0df58ea8d2d8d25b31ad9d1528ed627b749b4b416abbdc05819208de0730"))
        Experiment.digest(joinpath(pkgdir(Titan),"src",file))==digest==
            Experiment.digest(joinpath(root,"source","src",file)) || error("Unknown $file")
    end
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    cfg.radiation.transient_ir && cfg.convection.enabled && uses_cia(cfg) &&
        cfg.radiation.flux_tie_lo==0.1 && cfg.mesh.mode==:eulerian || error("Expected cloud")
    initial=archived_cloud_state(root,cfg,0)
    records=readlines(schedule)[2:end]
    save=stop!==nothing
    contract=save ? stream_contract(root,pin,schedule,capacity,ray_rows) : nothing
    if isnothing(resume)
        st,s,history=initial,Stream(initial.r,capacity),LightSlab[]
    else
        save || error("Resume requires a checkpoint destination step")
        st,s,history=read_stream(resume,cfg,initial,contract)
    end
    runtime[]=s
    stage=copy(st)
    L=Experiment.check_layout(st,cfg)
    nk=NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines=H2Coupling(replay_tables(lit,cfg),st.nz)
    mkdir(dir)
    last_step=save ? stop : length(records)
    last_step>st.step || error("No steps to advance")
    for step in st.step+1:last_step
        cap=Inf
        if step<=length(records)
            n,_,t,lo,dt=split(records[step],',')[1:5]
            parse(Int,n)==step || error("Nonsequential schedule")
            cap=parse(Float64,dt)
        end
        before=copy(st)
        gm=nk.gmres_total
        transfers,reuses=lines.transfers,lines.reuses
        s.calls=0
        measured=@timed advance_step!(st,nk,cfg,bc,L;lines,dt_cap=cap,st_g_out=stage)
        r=measured.value
        r.ok && r.mode==:trbdf2 && s.calls>0 && st.step==step && st.r==before.r &&
            (step>length(records) || _clock(st)==(parse(Float64,t),parse(Float64,lo))) ||
            error("Unmatched step $step at $(_clock(st)), mode $(r.mode)")
        record!(dir,st,stage,before,L,r,s,measured,nk.gmres_total-gm,cfg,bc)
        s.old=s.endpoint
        s.source=nothing
        s.dt1=NaN
        if save
            remember!(history,s.stages,last(st.r))
            path=joinpath(dir,"checkpoint-$step")
            cost=@timed write_stream(path,st,cfg,s,history,contract)
            Experiment.append_row(joinpath(dir,"restart.csv"),(;step,st.dt_next,
                transfers=lines.transfers-transfers,reuses=lines.reuses-reuses,
                newton_rejections=st.ctrl.n_reject_newton-before.ctrl.n_reject_newton,
                error_rejections=st.ctrl.n_reject_err-before.ctrl.n_reject_err,
                slabs=length(history),pieces=length(s.old.pieces),
                angular=angular_digest(s.old),bytes=filesize(joinpath(path,"stream.h5"))))
            Experiment.append_row(joinpath(dir,"writes.csv"),(;step,cost.time,cost.bytes))
        end
    end
    verify_cloud_inputs(root,pin,0,23)
end
function use_ray_rows!(root)
    file=joinpath(pkgdir(Titan),"src","hydro","ResidualAssembly.jl")
    Experiment.digest(file)==Experiment.digest(joinpath(root,"source/src/hydro/ResidualAssembly.jl"))==
        ASSEMBLY_SHA ||
        error("Unexpected residual assembly")
    src=read(file,String)
    body=src[first(findfirst("function residual!(",src)):end]
    flux="if value(wt) > 0.0\n                    # Both closures"
    row="R[off + ie] = rad_tr_g + xch_g"
    count(flux,body)==count(row,body)==1 || error("Unexpected flux constraint")
    # At unit streaming weight the face row equates the lab power
    # to c times the ray integral. Eliminate the former only from
    # energy transport. Keep the comoving flux in all force terms.
    guard="""
        if g==1 && ir_power!==nothing && value(wt)!=1
            error("Ray substitution requires pure streaming")
        end
    """
    change="""
        if g==1 && ir_power!==nothing
            force = _force_work(zero(T),k,nz,dmθ,uθ,chi_mom,Fθ,g,bc)
            rad_tr_g = storage/dt + C_LIGHT*(ir_power[k+1]-ir_power[k]) + force
        end
    """
    Base.include_string(Titan.Residuals,replace(body,flux=>guard*flux,row=>change*row),file)
end

if ARGS==["--test"]
    include("../test/test_ir_coupled.jl")
else
    ray_rows=!isempty(ARGS) && first(ARGS)=="--ray-rows"
    ray_rows && popfirst!(ARGS)
    option(key)=!isempty(ARGS) && startswith(first(ARGS),key*"=") ?
        split(popfirst!(ARGS),'=';limit=2)[2] : nothing
    stop=option("--checkpoints")
    resume=option("--resume")
    length(ARGS)==6 || error("Expected [--ray-rows] [--checkpoints=LAST [--resume=BUNDLE]] TABLES ROOT PIN SCHEDULE NEW_DIR CAPACITY")
    ray_rows && use_ray_rows!(ARGS[2])
    Base.invokelatest(run_cloud,ARGS[1:5]...,parse(Int,ARGS[6]),ray_rows,
                      isnothing(stop) ? nothing : parse(Int,stop),resume)
end
