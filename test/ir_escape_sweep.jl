# Prescribed IR history. Advance signed intensities with the production
# operator alone, retaining the original annular grid and no moment matching.
using Titan, LinearAlgebra
using Titan.Constants: C_LIGHT
using Titan.Trbdf2: GAMMA, B_BDF, C2
import Titan.TimeRays as Rays
include("../scripts/ir_chord_disk.jl")

function escape_grid(r,pieces)
    # Limit the radial width, retaining every physical shell edge.
    dr=diff(r)
    counts=ceil.(Int,pieces .* (dr ./ maximum(dr)))
    parent=[k for k in eachindex(counts) for _ in 1:counts[k]]
    chord_disk(r,counts,parent),parent
end

function escape_source(a,b,t,cut,parent)
    chi=@. (1-t)*a.chi+t*b.chi
    q=@. (1-t)*a.q+t*b.q
    if cut && a.step>=360
        q[1:90].=0.
    end
    chi[parent],q[parent]
end

function propagate(data,r,bath,pieces,steps,cut)
    grid,parent=escape_grid(r,pieces)
    old=zeros(length(grid.length),4)
    stage,tr,bdf=similar(old),similar(old),similar(old)
    f=Rays.field(grid,stage)
    for (a,b) in zip(data,data[2:end])
        dt=((b.time-a.time)+(b.lo-a.lo))/steps
        @assert dt>0
        function advance(h,prior,t)
            chi,q=escape_source(a,b,t,cut,parent)
            Rays.advance!(f,Rays.field(grid,prior),grid,chi,q,C_LIGHT*h,0.;profile_bath=bath)
        end
        for j in 1:steps
            advance(dt*GAMMA/2,old,(j-1+GAMMA/2)/steps)
            Rays.extrapolate!(tr,old,stage,1.)
            Rays.extrapolate!(bdf,old,tr,B_BDF)
            advance(dt*C2,bdf,j/steps)
            copyto!(old,stage)
        end
    end
    (;segments=length(grid.length),flux=C_LIGHT*f.power_c[end]/(4*sum(grid.area)))
end

function escape_inputs(path)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    lines=readlines(path)
    names=Tuple(Symbol.(split(first(lines),',')))
    values=[NamedTuple{names}(Tuple(parse.(Float64,split(l,',')))) for l in lines[2:end]]
    bath=only(unique(getproperty.(values,:bath)))
    r=[0.;getproperty.(values[1:101],:r)]
    data=map(Iterators.partition(values,101)) do block
        a=first(block)
        @assert getproperty.(block,:k)==1:101 && getproperty.(block,:r)==r[2:end]
        @assert all(b->(b.step,b.time_s,b.time_lo_s)==(a.step,a.time_s,a.time_lo_s),block)
        (;step=Int(a.step),time=a.time_s,lo=a.time_lo_s,chi=getproperty.(block,:chi),q=getproperty.(block,:q))
    end
    start=only(filter(a->a.step==360,data))
    @assert last(data).step==1021 && C_LIGHT*(last(data).time-start.time)<r[end]-r[91]
    data,r,bath
end

function run(path,out)
    @assert !ispath(out)
    data,r,bath=escape_inputs(path)
    open(out,"w") do io
        println(io,"pieces,steps,segments,flux,cut,early_leak")
        for p in (1,4,16,64), n in (1,2,4)
            full=propagate(data,r,bath,p,n,false)
            cut=propagate(data,r,bath,p,n,true)
            println(io,join((p,n,full.segments,full.flux,cut.flux,full.flux-cut.flux),','))
            flush(io)
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && run(ARGS...)
