# Discrete periodic response of the production IR sweep on prescribed material.
# Solve for a harmonic particular solution along each ray, then verify both
# quadratures by stepping the real solver from the resulting periodic state.
using Titan, LinearAlgebra
using Titan.Constants: C_LIGHT
using Titan.Trbdf2: GAMMA, B_BDF, C2
import Titan.TimeRays as Rays
include("../scripts/ir_chord_disk.jl")

# For each half segment, exit = e I + a old + b Q and
# mean = f I + d old + g Q. Probe where the inferred incident total
# is positive. The physical amplitude is checked by the actual sweep.
function coefficients(x,y)
    probe(i,u,q)=Rays.reconstructed_segment(i,u,0.,q,x,y,1.)
    e,_,_,f,fl=probe(1.,0.,0.)
    _,_,a,d,dl=probe(0.,1.,0.)
    _,_,b,g,gl=probe(0.,0.,1.)
    (;e,a,b,f=f+fl,d=d+dl,g=g+gl)
end

# m and z are the mean at the TR midpoint and BDF endpoint. Express
# both relative to the phase at the end of the step. The previous
# endpoint has amplitude lag*z, the TR endpoint 2m-lag*z.
function segment(M,Z,x,Q,y,lag,mid)
    t=coefficients(x,y*2/GAMMA)
    b=coefficients(x,y/C2)
    a=t.f*M+t.g*Q*mid
    c=b.f*Z+b.g*Q
    z=(c+2*(1+B_BDF)*b.d*a)/(1+b.d*lag*((1+2B_BDF)-2*(1+B_BDF)*t.d))
    m=a+t.d*lag*z
    history=2*(1+B_BDF)*m-(1+2B_BDF)*lag*z
    (t.e*M+t.a*lag*z+t.b*Q*mid,b.e*Z+b.a*history+b.b*Q,m,z)
end

function response(g,chi,q,h,lag,mid)
    n=length(chi)
    prior=zeros(ComplexF64,length(g.length),2)
    midpoint=similar(prior)
    final=similar(prior)
    flux=0im
    for j in eachindex(g.turn)
        M=Z=0.0im
        for (d,span) in ((1,n:-1:g.turn[j]),(2,g.turn[j]:n)), k in span
            i=g.offset[j]+k
            L=g.length[i]
            M,Z,m,z=segment(M,Z,L*chi[k],L*q[k],L/h,lag,mid)
            prior[i,d]=lag*z
            midpoint[i,d]=m
            final[i,d]=z
        end
        flux+=g.area[j]*Z
    end
    (;prior,midpoint,final,flux=flux/sum(g.area))
end

function verify(g,chi,q,bath,h,mid,sol)
    scale=bath/16
    mismatch=0.
    low=Inf
    for part in (real,imag)
        prior=hcat(scale.*part.(sol.prior),zeros(size(sol.prior)))
        function advance(old,dt,src)
            out=similar(prior)
            field=Rays.field(g,out)
            Rays.advance!(field,Rays.field(g,old),g,chi,src,dt,0.;profile_bath=bath)
            out,field.power_c[end]/sum(g.area)
        end
        m,_=advance(prior,h*GAMMA/2,(scale*part(mid)).*q)
        tr=Rays.extrapolate!(similar(m),prior,m,1.)
        bdf=Rays.extrapolate!(similar(m),prior,tr,B_BDF)
        z,F=advance(bdf,h*C2,(scale*part(1.0+0im)).*q)
        mismatch=max(mismatch,abs(F/scale-part(sol.flux)))
        for (stage,goal) in ((m,sol.midpoint),(z,sol.final)), d in 1:2, i in axes(stage,1)
            value=(stage[i,d]+stage[i,d+2])/scale
            mismatch=max(mismatch,abs(value-part(goal[i,d])))
            low=min(low,1+value/16,1+(tr[i,d]+tr[i,d+2])/bath)
        end
    end
    @assert low>0 && isfinite(mismatch)
    (;mismatch,low)
end

function periodic_inputs(visit,path)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    lines=readlines(path)
    names=Tuple(Symbol.(split(first(lines),',')))
    data=[NamedTuple{names}(Tuple(parse.(Float64,split(l,',')))) for l in lines[2:33]]
    @assert [a.k for a in data]==1:32 && all(a->a.chi>0,data)
    r=[0.;getproperty.(data,:r)]
    bath=only(unique(getproperty.(data,:bath)))
    for rings in (1,4,16), pieces in (1,4,16)
        counts=[k>=30 ? pieces : 1 for k in 1:32]
        parent=[k for k in eachindex(counts) for _ in 1:counts[k]]
        g=chord_disk(Rays.disk(r,rings),counts,parent)
        chi=[data[k].chi for k in parent]
        for source in (30,32), period in (1,4,64), steps in (8,32,128,512,2048)
            q=chi.*(parent.==source)
            h=period*r[end]/steps
            visit(g,chi,q,bath,h,source,rings,pieces,period,steps)
        end
    end
end

function run(path,out)
    @assert !ispath(out)
    open(out,"w") do io
        println(io,"source,rings,pieces,period,seconds,steps,segments,real,imag,mismatch,low")
        periodic_inputs(path) do g,chi,q,bath,h,source,rings,pieces,period,steps
            lag=cispi(-2/steps)
            mid=(lag+cispi(-2*(1-GAMMA)/steps))/2
            sol=response(g,chi,q,h,lag,mid)
            v=verify(g,chi,q,bath,h,mid,sol)
            println(io,join((source,rings,pieces,period,h*steps/C_LIGHT,steps,
                length(g.length),real(sol.flux),imag(sol.flux),v.mismatch,v.low),','))
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && run(ARGS...)
