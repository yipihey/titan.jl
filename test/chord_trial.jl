# Offline numerical branch only. Hold gas shells, angular quadrature
# and the moment equations fixed. The history is longer in the trial
# checkpoints. One immutable path layout per Julia process.
include("../scripts/ir_chord_disk.jl")

struct ChordLayout
    disk::Rays.Disk
    parent::Vector{Int}
    faces::Vector{Int}
    pieces::Vector{UnitRange{Int}}
    physical::Vector{Int}
end

function ChordLayout(r,counts)
    parent=[j for j in eachindex(counts) for _ in 1:counts[j]]
    fine=chord_disk(r,counts,parent)
    faces=vcat(1,1 .+ cumsum(counts))
    pieces=UnitRange{Int}[]
    physical=Int[]
    for i in eachindex(counts), k in i:length(counts)
        a=fine.offset[i]+faces[k]
        push!(pieces,a:a+counts[k]-1)
        push!(physical,k)
    end
    @assert first(first(pieces))==1 && last(last(pieces))==length(fine.length)
    @assert all(last(pieces[i])+1==first(pieces[i+1]) for i in 1:length(pieces)-1)
    ChordLayout(fine,parent,faces,pieces,physical)
end

# For an unchanged half chord preserve both words exactly. For equal
# pieces integrate by length. Weight one parent mean per angular ray
# in K/J, the same pressure quadrature as in the control.
function collapse_chords(grid,history,layout,out=Rays.field(grid,similar(history,length(grid.length),4)))
    for (id,span) in enumerate(layout.pieces)
        for (d,high,low) in ((1,out.inward,out.in_lo),(2,out.outward,out.out_lo))
            a=history[first(span),d]
            b=history[first(span),d+2]
            for t in first(span)+1:last(span)
                a,e=Rays._store(a,history[t,d])
                b+=e+history[t,d+2]
            end
            high[id],low[id]=length(span)==1 ? (a,b) : Rays._store(a/length(span),b/length(span))
        end
    end
    Rays.moments!(out,grid)
    out
end

function chord_buffers(stage,layout,S)
    g=layout.disk
    grid=stage.grid.disk
    trial=similar(stage.old,S)
    old=Rays.field(g,stage.old)
    fine=Rays.field(g,trial)
    exits=similar(fine.outward)
    out=Rays.field(grid,similar(trial,length(grid.length),4))
    physical_exits=similar(exits,length(layout.pieces))
    ext=similar(exits,length(layout.parent))
    (;trial,old,fine,exits,out,physical_exits,ext,src=similar(ext),layout,stage)
end

# Reuse is only for repeated evaluations of the same frozen stage.
# A diagnostic sink owns its returned history and cannot share buffers.
function chord_sweep(w,stage,bath,dt,θ,χ::Vector{S},emit,sink,edge,cfg,layout,scratch=nothing) where S
    if scratch!==nothing
        @assert sink===nothing && scratch.stage===stage && scratch.layout===layout
        @assert eltype(scratch.trial)===S
    end
    (;trial,old,fine,exits,out,physical_exits,ext,src)=
        isnothing(scratch) ? chord_buffers(stage,layout,S) : scratch
    h=C_LIGHT*θ*dt
    copyto!(ext,view(χ,layout.parent))
    copyto!(src,view(emit,layout.parent))
    Rays.advance!(fine,old,layout.disk,ext,src,h,0.;exits,profile_bath=bath)
    collapse_chords(stage.grid.disk,trial,layout,out)
    out.power_c.=view(fine.power_c,layout.faces)
    for k in eachindex(χ)
        span=layout.faces[k]:layout.faces[k+1]-1
        out.change[k]=sum(view(fine.change,span))/length(span)
    end
    for (i,span) in enumerate(layout.pieces)
        physical_exits[i]=exits[last(span)]
    end
    Rays.factors!(view(w.f_edd,1,:),stage.grid,out,bath)
    if sink!==nothing
        sink[:before_match]=(copy(out.outward),copy(out.out_lo))
    end
    m=Titan.Residuals._match_ir!(w,stage.grid,out,physical_exits,bath,h,χ,edge,cfg)
    if sink!==nothing
        sink[:ir_match]=m
        sink[:ir_trial]=trial
        sink[:ir_bath]=bath
        sink[:ir_sweep]=out
        sink[:ir_chi]=χ
    end
    out.power_c
end

# The gain propagated by _match_ir! contributes a homogeneous
# exponential. Divide its half-chord mean over the pieces in normalized
# geometric progression. Inward beams receive no face gain.
function match_pieces!(sink,h,layout)
    out=sink[:ir_sweep]
    old,lo=sink[:before_match]
    trial=sink[:ir_trial]
    for (id,span) in enumerate(layout.pieces)
        length(span)==1 && continue
        k=layout.physical[id]
        depth=(sink[:ir_chi][k]+inv(h))*layout.disk.length[first(span)]
        added=(out.outward[id]-old[id])+(out.out_lo[id]-lo[id])
        delta=added*length(span)*expm1(-depth)/expm1(-depth*length(span))
        trans=exp(-depth)
        for t in span
            trial[t,2],trial[t,4]=Rays._store(trial[t,2],trial[t,4]+delta)
            delta*=trans
        end
    end
end

# The moment projection rescales every angular mean by the same factor
# within a gas shell. Apply it to the actual saved intensities too.
function project_pieces!(sink,grid,layout)
    shift=sink[:ir_shift]
    isnothing(shift) && return
    out=sink[:ir_sweep]
    trial=sink[:ir_trial]
    bath=sink[:ir_bath]
    for (id,span) in enumerate(layout.pieces)
        if length(span)==1
            t=first(span)
            trial[t,1]=out.inward[id]
            trial[t,2]=out.outward[id]
            trial[t,3]=out.in_lo[id]
            trial[t,4]=out.out_lo[id]
            continue
        end
        k=layout.physical[id]
        for d in 1:2,t in span
            I=(bath+trial[t,d])+trial[t,d+2]
            increment=shift[k]*(I/(bath+sink[:ir_excess][k]))
            trial[t,d],trial[t,d+2]=Rays._store(trial[t,d],trial[t,d+2]+increment)
        end
    end
    # Check the shell and ray means passed back to the solver. Never
    # repair a discrepancy. The summation budget is one spacing per
    # piece plus the operations that distribute gain and projection.
    check=collapse_chords(grid,trial,layout)
    for (a,b) in ((check.inward,out.inward),(check.outward,out.outward))
        for (id,span) in enumerate(layout.pieces)
            length(span)==1 && continue
            scale=max(bath,abs(a[id]),abs(b[id]),abs(sink[:ir_excess][layout.physical[id]]))
            @assert abs(a[id]-b[id])<=(length(span)+16)*eps(scale)
        end
    end
end

# Single-threaded replay only. Keep one set of arrays per scalar type,
# replace it when the stage changes and never return a borrowed vector.
const stage_buffers=Dict{DataType,Any}()
function reuse_sweep(w,stage,bath,dt,θ,χ::Vector{S},emit,sink,edge,cfg,layout) where S
    args=(w,stage,bath,dt,θ,χ,emit,sink,edge,cfg,layout)
    sink===nothing || return chord_sweep(args...)
    buf=get(stage_buffers,S,nothing)
    if isnothing(buf) || buf.stage!==stage || buf.layout!==layout
        buf=stage_buffers[S]=chord_buffers(stage,layout,S)
    end
    copy(chord_sweep(args...,buf))::Vector{S}
end

function install_chords(layout,reuse,interface=false)
    dir=joinpath(pkgdir(Titan),"src")
    for (name,digest) in (("State.jl","453a0b41b53cd6ea8124c6ad276c6574bfccbc63acf62e87957b6c6b8d5eda7c"),
                         ("hydro/IRPower.jl","c5bfe8f81c49501a72289f6bc7f5cd9bebeabe12336abd1e0024e3f437d475a1"),
                         ("radiation/TimeRays.jl","5e915092143493fb14c3df0b28bd17700442588824ce34daae38211203f02b97"))
        @assert Experiment.digest(joinpath(dir,name))==digest
    end
    @eval const CHORDS=$layout
    @eval Titan.State function ir_shape(nz::Int,cfg)
        @assert nz==101 && cfg.radiation.transient_ir && cfg.radiation.ir_rings==1
        (length(Main.CHORDS.disk.length),4)
    end
    file=joinpath(dir,"hydro/ResidualAssembly.jl")
    supported=("7e488dfb5af5743429208859c5c1d89c7e7f5e25f86445a7d41f5ae661f24c3e",)
    _,sweep=pinned_method(file,"_ir_sweep!";supported)
    _,finish=pinned_method(file,"_ir_history!";supported)
    sweep=replace(sweep,"old = TimeRays.field(grid,stage.old)"=>
        "old = stage.snapshot ? Main.collapse_chords(grid,stage.old,Main.CHORDS) : nothing",
        "_ir_advance!(w,stage,old,"=>"Main.chord_sweep(w,stage,",
        ",edge,cfg) :"=>",edge,cfg,Main.CHORDS) :",
        ",sink,edge,cfg)\nend"=>",sink,edge,cfg,Main.CHORDS)\nend")
    @assert count("Main.CHORDS",sweep)==3
    if interface
        install_interface()
        sweep=replace(sweep,"Main.chord_sweep("=>"Main.refined_sweep(")
        return Base.include_string(Titan.Residuals,sweep,file)
    end
    reuse && (sweep=replace(sweep,"Main.chord_sweep("=>"Main.reuse_sweep("))
    finish=replace(finish,"    sink[:ir_shift] = TimeRays."=>
        "    Main.match_pieces!(sink,h,Main.CHORDS)\n    sink[:ir_shift] = TimeRays.",
        "match.increments)\nend"=>"match.increments)\n    Main.project_pieces!(sink,stage.grid.disk,Main.CHORDS)\nend")
    @assert count("Main.CHORDS",finish)==2
    Base.include_string(Titan.Residuals,sweep*finish,file)
end

function prepare_chords(lit,s,cfg,bc,out,bins,shape,reuse,interface=false)
    @assert s.nz==101 && s.step==1396 && cfg.radiation.reconstruct_ir && cfg.radiation.matched_ir
    replay_tables(lit,cfg)
    (;geo,χ,q,bath)=frozen_medium(s,cfg,bc)
    @assert geo.disk.rings==1
    counts=[30<=k<=34 ? bins : 1 for k in 1:s.nz]
    layout=ChordLayout(s.r,counts)
    trial=zeros(length(layout.disk.length),4)
    for (id,span) in enumerate(layout.pieces), d in 1:2
        k=layout.physical[id]
        mean=big(s.ir_history[id,d])+s.ir_history[id,d+2]
        if length(span)==1 || shape=="flat"
            trial[span,d].=s.ir_history[id,d]
            trial[span,d+2].=s.ir_history[id,d+2]
        else
            split_mean!(trial,d==1 ? reverse(span) : span,d,mean,bath,geo.disk.length[id],χ[k],q[k])
        end
        recovered=sum(big(trial[i,d])+trial[i,d+2] for i in span)/length(span)
        @assert abs(recovered-mean)<=length(span)*eps(Float64)^2*max(bath,abs(mean))
        @assert all(i->(bath+trial[i,d])+trial[i,d+2]>=0,span)
    end
    s.ir_history=trial
    install_chords(layout,reuse,interface)
    Base.invokelatest(Titan.save_checkpoint,joinpath(out,"initial.h5"),s,cfg)
    Experiment.append_row(joinpath(out,"layout.csv"),
        (;bins,shape,first=30,last=34,segments=size(trial,1),bath))
end
