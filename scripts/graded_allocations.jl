# Single-threaded offline replay. Add timing methods in this process only.
include("refine_cloud_step.jl")
using Profile, ForwardDiff
using Titan.Residuals: BoundarySpec, OldStageData, NewtonScales, EqLayout
import Titan.Residuals: residual!
import Titan.Trbdf2: _transfer!

mutable struct Meter
    calls::Int
    wall::Float64
    bytes::Int
    allocations::Int
    gc::Float64
end
const meters = Dict{Symbol,Meter}()
function record!(phase,t)
    m = get!(meters,phase,Meter(0,0.,0,0,0.))
    m.calls += 1
    m.wall += t.time
    m.bytes += t.bytes
    m.allocations += Base.gc_alloc_count(t.gcstats)
    m.gc += t.gctime
    t.value
end

function residual!(R::Vector{T},δ::AbstractVector{T},st::SimState,old::OldStageData,
                   sc::NewtonScales,cfg::TitanConfig,bc::BoundarySpec,L::EqLayout,
                   dt::Float64,θ::Float64;kwargs...) where {T<:Real}
    sig = Tuple{AbstractVector{T},AbstractVector{T},SimState,OldStageData,NewtonScales,
                TitanConfig,BoundarySpec,EqLayout,Float64,Float64}
    phase = T===Float64 ? :primal : ForwardDiff.npartials(T)==1 ? :jv : :band
    t = @timed invoke(residual!,sig,R,δ,st,old,sc,cfg,bc,L,dt,θ;kwargs...)
    record!(phase,t)
end

function _transfer!(lines::H2Coupling,sink,cfg::TitanConfig,bc;guess=nothing)
    t = @timed invoke(_transfer!,Tuple{H2Coupling,Any,Any,Any},lines,sink,cfg,bc;guess)
    record!(:transfer,t)
end

function sampled(out)
    groups = Dict{Tuple{String,Int,String},Tuple{Int,Int}}()
    for a in Profile.Allocs.fetch().allocs
        k = findfirst(f->occursin("/src/",String(f.file)) &&
            !occursin("/julia/",String(f.file)),a.stacktrace)
        isnothing(k) && continue
        f = a.stacktrace[k]
        key = (basename(String(f.file)),Int(f.line),replace(String(f.func),','=>'_'))
        n,b = get(groups,key,(0,0))
        groups[key] = (n+1,b+Int(a.size))
    end
    for ((file,line,func),(samples,bytes)) in sort(collect(groups);by=r->-last(last(r)))
        Experiment.append_row(joinpath(out,"sample.csv"),(;file,line,func,samples,bytes))
    end
end

# An optional interval directory supplies a pair produced by the trial
# solver. The archived run still determines the tables, config and BCs.
# Both paths require an exact step replay before reporting any timings.
function allocation_profile(lit,run,out,arg,mode="sample",interval=nothing)
    mode in ("sample","timing") || error("Choose sample or timing")
    tables = replay_tables(lit,run)
    latest,cfg,bc = Experiment.restore(run;exact_runtime=isnothing(interval))
    step = parse(Int,arg)
    0<step<=latest.step && Threads.nthreads()==1 || error("Need published step and one thread")
    paths = if isnothing(interval)
        [joinpath(run,"ck",@sprintf("ck_%09d.h5",i)) for i in (step-1,step)]
    else
        [joinpath(interval,"step-$i.h5") for i in (step-1,step)]
    end
    hashes = Experiment.digest.(paths)
    (initial,a),(reference,b) = load_checkpoint.(paths)
    cfg==a==b && initial.step==step-1 && reference.step==step || error("Invalid checkpoints")
    L = Experiment.check_layout(initial,cfg)
    mkdir(out)
    function replay(pass)
        st = copy(initial)
        nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines = H2Coupling(tables,st.nz)
        check_h2_mode(st,cfg,lines)
        # Reconstruct the previous endpoint's transfer cache before the timer.
        sink = _line_snapshot(st,build_old_stage(st,cfg),cfg,bc,L,st.dt_next,1.,nothing)
        _transfer!(lines,sink,cfg,bc)
        lines.ws.pops==st.h2_pops || error("Population mismatch")
        start = lines.transfers
        empty!(meters)
        stage = copy(st)
        midpoint_log,error_log = NamedTuple[],NamedTuple[]
        t = @timed advance_step!(st,nk,cfg,bc,L;lines,st_g_out=stage,midpoint_log,error_log)
        r = record!(:total,t)
        r.ok && isequal(st,reference) || error("Replay did not reproduce")
        row = (;step,pass,start_sha=hashes[1],end_sha=hashes[2],r.dt_used,r.niters,
               gmres=nk.gmres_total,transfers=lines.transfers-start,lines.reuses,
               compile_s=t.compile_time,peak_rss=Sys.maxrss())
        Experiment.append_row(joinpath(out,"work.csv"),row)
        for (phase,m) in meters
            Experiment.append_row(joinpath(out,"phases.csv"),
                (;pass,phase,m.calls,m.wall,m.bytes,m.allocations,m.gc))
        end
        println(row)
        flush(stdout)
    end
    replay("cold")
    Profile.init(n=4_000_000,delay=0.005)
    Profile.clear()
    @profile replay("warm")
    open(joinpath(out,"flat.txt"),"w") do io
        Profile.print(IOContext(io,:displaysize=>(100,240));format=:flat,sortedby=:count,mincount=5,C=false)
    end
    if mode=="sample"
        Profile.Allocs.clear()
        Profile.Allocs.@profile sample_rate=0.0005 replay("sample")
        sampled(out)
    end
    hashes==Experiment.digest.(paths) || error("Reference changed")
end

abspath(PROGRAM_FILE)==(@__FILE__) && allocation_profile(ARGS...)
