# Exercise mutable workspace ownership and dispatch in a fresh process.
using Test,ForwardDiff
include("../scripts/mixed_ir_workspace.jl")
const scatter_counts=zeros(Int,5)
const scatter_inner=Ref(0)
mutable struct ExampleStream
    old::Vector{Float64}
    midpoint::Vector{Float64}
    source::Union{Nothing,Vector{Float64}}
    prepared::NamedTuple
    dt1::Float64
    scratch::IdDict{DataType,Any}
end
ExampleStream()=ExampleStream([1.],[2.],nothing,(h=NaN,),NaN,IdDict{DataType,Any}())

function transport!(s,guess,bath,dt::Float64,theta,chi,q,scatter,sink)
    scatter_counts[3]+=1
    scatter_inner[]+=2
    s.source=theta==0.5 ? s.old : s.midpoint
    s.prepared=(h=dt*theta,)
    q .+= scatter
    (energy=copy(q),average=copy(guess),power_c=copy(chi)),(average=copy(scatter),),[dt+bath+theta]
end

@testset "Stream-local IR response" begin
    s=ExampleStream()
    function sweep(;stream=s,guess=[0.],bath=2.,dt=3.,theta=0.5,chi=[4.],
                    emission=[5.],scatter=[6.],sink=nothing)
        w=ray_workspace(stream)
        n,h=w.requests,w.hits
        result=transport!(stream,guess,bath,dt,theta,chi,emission,scatter,sink)
        (;result,emission,hit=w.hits>h,eligible=w.requests>n)
    end
    a=sweep()
    @test a.eligible && !a.hit
    # Regular and frozen calls with an identical primal field.
    b=sweep(guess=view([0.],:))
    @test b.hit && a.result==b.result && a.emission==b.emission==[11.]
    @test (ray_workspace(s).sweeps,ray_workspace(s).inner)==(3,2)
    for r in (a,b)
        out,p,seed=r.result
        for v in (out.energy,out.average,out.power_c,p.average,seed,r.emission)
            fill!(v,-1.)
        end
    end
    @test sweep().result==((energy=[11.],average=[0.],power_c=[4.]),(average=[6.],),[5.5])
    @test sweep().emission==[11.]
    other=ExampleStream()
    other.old=s.old
    @test !sweep(stream=other).hit
    @test sweep().hit && sweep(stream=other).hit
    @test ray_workspace(s)!==ray_workspace(other)
    for diff in ((guess=[-0.],),(chi=[nextfloat(4.)],),(emission=[nextfloat(5.)],),
                 (scatter=[nextfloat(6.)],),(theta=1.,),(bath=nextfloat(2.),),(dt=nextfloat(3.),))
        @test !sweep(;diff...).hit
        @test !sweep().hit
    end
    s.prepared=(h=0.,)
    @test !sweep().hit
    s.source=nothing
    @test !sweep().hit
    s.old=copy(s.old)
    s.source=s.old
    @test !sweep().hit
    s.dt1=3.
    @test !sweep().hit
    @test !sweep(sink=Dict()).eligible
    @test !sweep(guess=ForwardDiff.Dual.(1.,[1.])).eligible
    @test !sweep(chi=ForwardDiff.Dual.(4.,[1.])).eligible
    @test !sweep(guess=Float32[0.]).eligible
    delete!(s.scratch,typeof(ray_workspace(s)))
    @test !sweep().hit && iszero(ray_workspace(s).hits)
end
