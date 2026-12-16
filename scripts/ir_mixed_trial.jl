# Standalone experiment with a versioned checkpoint. Reuse the exact Run
# 66 driver, its time controller and line solver. Adapt only the pinned
# implementation in this process. Never export a native solver restart.
using SHA, TOML
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh Julia process")
length(ARGS)==7 || error("Expected TABLES RUN PIN SCHEDULE PARENT STOP NEW_DIR")

function pinned(name,expected)
    file=joinpath(@__DIR__,name)
    src=read(file,String)
    bytes2hex(sha256(src))==expected || error("Unexpected $name")
    src
end
function amend(src,edits...)
    for (key,val) in edits
        count(key,src)==1 || error("Expected one matching fragment for $key")
        src=replace(src,key=>val)
    end
    src
end
function load_fragment(name,src)
    Base.include_string(Main,src,joinpath(@__DIR__,name))
end
const baseline=pinned("cloud_ir_coupled.jl","d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde")
const mixed_source=pinned("stream_mixed_probe.jl","00a9b6144a6f2a365d3151da82a64df06cfaed16ec71e3e0df51d30a972dc770")
const adaptive_source=pinned("stream_scatter_adaptive.jl","3f8c8f0ad8e069596da228fca163d19ee3c5be92880cf479ff11bc6f93a73b8e")

# Preserve the history of every crossing as a per-shell increment. Legacy
# bundles contain none. A mixed bundle missing any shift must fail.
function load_restart()
    file="ir_stream_restart.jl"
    text=pinned(file,"98804debbfe1807d87124024ccc3f9bdbce10c4865d7f5b50f183c564f0f972f")
    load_fragment(file,amend(text,
        "q::Vector{Float64}"=>"q::Vector{Float64}\n    shift::Vector{Float64}",
        "copy(a.q)"=>"copy(a.q),copy(a.shift)",
        "for key in (:χ,:q)"=>"for key in (:χ,:q,:shift)",
        "attrs(f)[\"format_version\"]=STREAM_FORMAT"=>"attrs(f)[\"format_version\"]=TRIAL_FORMAT",
        "==STREAM_FORMAT ||"=>"==contract[\"format\"] ||",
        "x=LightSlab(h[i],χ[:,i],q[:,i])"=>"""
            shift=contract["format"]==TRIAL_FORMAT ? data["shift"][:,i] : zeros(st.nz)
            x=LightSlab(h[i],χ[:,i],q[:,i],shift)""",
        "s.capacity>0 && CT.reduce_history!"=>"""
            project_increment!(next,x.shift,bath) || error("Invalid angular shift")
            s.capacity>0 && CT.reduce_history!"""))
end

const TRIAL_FORMAT="titan-mixed-characteristics-v1"
const inputs=Dict(200=>"a7d65ae7f33e419b4e445df2debd146ef223b6feecdb46a99084322e7d86740b",
    229=>"436545966c23802863ab622b2d5132ea340c5e2f57cc741d47d427e32c199009",
    230=>"47f28a4151c9428b01c0122694e808020d78a4ead50fab615e5274dcb7f08611")
function trial_read(path,cfg,initial,contract)
    file=joinpath(path,"stream.h5")
    original=deepcopy(contract)
    digest=Experiment.digest(file)
    legacy=digest in values(inputs)
    parent=legacy ? digest : TOML.parse(h5read(file,"contract"))["ancestor"]
    parent in values(inputs) || error("Unknown parent")
    contract["ancestor"]=parent
    contract["format"]=TRIAL_FORMAT
    for name in ("ir_mixed_trial","ir_mixed_increment","ir_mixed_response","ir_transport_power",
                 "stream_scatter_adaptive","ir_scatter_acceleration","stream_mixed_probe")
        contract["methods"][name*".jl"]=Experiment.digest(joinpath(@__DIR__,name*".jl"))
    end
    state=read_stream(path,cfg,initial,legacy ? original : contract)
    start=only(k for (k,v) in inputs if v==parent)
    (legacy ? state[1].step==start : state[1].step>start) || error("Inconsistent origin")
    state
end

# All changed mean energies enter the normal gas, continuum, pressure
# and work expressions through one variable. Retain the angular K/J.
function trial_sweep!(w,old,En,cfg,bc,bath,dt,theta,molecular,freeze,sink)
    !old.ir.snapshot && molecular || error("Expected transient molecular IR")
    chi=similar(w.dθ)
    q=similar(chi)
    _ir_coefficients!(chi,q,w,bc,bath,molecular)
    scatter=w.dθ.*view(w.sig_s_m,1,:)
    s=runtime[]
    guess=view(w.Eθ,1,:)
    out,p,seed=if freeze
        transport!(s,value.(guess),bath,dt,theta,value.(chi),value.(q),value.(scatter),nothing)
    else
        transport!(s,guess,bath,dt,theta,chi,q,scatter,sink)
    end
    input=theta==0.5 ? s.old : s.midpoint
    h=C_LIGHT*(theta==0.5 ? dt*(1+B_BDF) : dt)
    change=mixed_means!(zero(chi),w,old,En,cfg,theta,input,out,seed,h,scatter)
    for k in eachindex(q)
        raw=bath+out.average[k]
        E=raw+change[k]
        w.Λ_line[1,k]-=C_LIGHT*w.mol_ir[k][2]*(E-w.Eθ[1,k])
        w.Eθ[1,k]=E
        w.f_edd[1,k]=(bath/3+p.average[k])/raw
    end
    if !freeze && !isnothing(sink)
        sink[:characteristics]=merge(sink[:characteristics],(;change,ray=copy(out.energy)))
    end
    out.power_c
end

function adjust_history(a)
    shift=mixed_endpoint(a)
    all(k->a.bath+a.out.average[k]+a.change[k]>0,eachindex(shift)) || return nothing
    project_increment!(a.out,shift,a.bath) || return nothing
    merge(a,(;shift))
end

function record_work(dir,n,s)
    @assert sum(scatter_counts)==s.calls
    Experiment.append_row(joinpath(dir,"work.csv"),
        (;step=n,s.calls,sweeps=sum(i*m for (i,m) in enumerate(scatter_counts)),
          inner=scatter_inner[],peak=findlast(>(0),scatter_counts)))
    fill!(scatter_counts,0)
    scatter_inner[]=0
end

function load_trial()
    start="abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh Julia process\")"
    driver=first(split(baseline,"if ARGS==[\"--test\"]"))
    load_fragment("cloud_ir_coupled.jl",amend(driver,start=>"",
        "include(\"ir_stream_restart.jl\")"=>"load_restart()",
        "st,s,history=read_stream("=>"st,s,history=trial_read(",
        "a=sink[:characteristics]\n    out=a.out"=>"a=adjust_history(sink[:characteristics])\n    isnothing(a) && return false\n    out=a.out",
        "a.depth<=cfg.radiation.flux_tie_lo || error(\"Left the streaming regime\")"=>
            "isfinite(a.depth) && a.defect<=cfg.solver.newton_tol || error(\"Invalid mixed stage\")",
        "(:lab,:χ,:q,:first,:scatter,:bath,:h,:depth)"=>
            "(:lab,:χ,:q,:first,:scatter,:bath,:h,:depth,:transport,:shift,:change,:ray,:defect,:pass)",
        "println(row)"=>"record_work(dir,n,s)\n    println(row)"))
    # The source mean of the last scatter pass is needed even when
    # evaluating an ordinary Newton residual without diagnostic output.
    adaptive=first(split(adaptive_source,"function record!"))
    load_fragment("stream_scatter_adaptive.jl",amend(adaptive,
        "@assert basename(PROGRAM_FILE)==\"stream_mixed_probe.jl\""=>"",
        "return out,p"=>"return out,p,seed"))
    rows=mixed_source[first(findfirst("function mixed_rows!(",mixed_source)):first(findfirst("function record!(",mixed_source))-1]
    hook="Base.include_string(Titan.Residuals,replace(rows,"
    load_fragment("stream_mixed_probe.jl",amend(rows,hook=>hook*"""
        "_ir_sweep!(rws,old.ir,bc,"=>"Main.trial_sweep!(rws,old,En,cfg,bc,",
    """))
end
load_trial()
include("ir_transport_power.jl")
include("ir_mixed_increment.jl")
mixed_rows!(ARGS[2])
Base.invokelatest(run_cloud,ARGS[1:4]...,ARGS[7],128,true,parse(Int,ARGS[6]),ARGS[5])
