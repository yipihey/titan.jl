# Manufactured calls test cache invalidation and ownership independently
# of the expensive integration. Run in a separate, single-thread process.
using Test
include("../scripts/reuse_frozen_ir.jl")
const scatter_counts=zeros(Int,4)
mutable struct MockTransport
    source::Any
    old::Vector{Float64}
    midpoint::Vector{Float64}
end

function transport!(s,guess,bath,dt::Float64,theta,chi,q,scatter,sink)
    scatter_counts[3]+=1
    s.source=theta==0.5 ? s.old : s.midpoint
    q .+= scatter
    out=(energy=copy(q),average=copy(guess),power_c=copy(chi))
    out,(average=copy(scatter),),fill(dt+bath+theta,length(q))
end

@testset "Frozen transport equality, lifetime and aliasing" begin
    s=MockTransport(nothing,[1.],[2.])
    function run(;stream=s,guess=[0.],bath=2.,dt=3.,theta=0.5,chi=[4.],
                  emission=[5.],scatter=[6.],sink=nothing)
        n=frozen_calls[]
        h=reused_calls[]
        # Transport overwrites the source. Give both calls the same input.
        emission=copy(emission)
        result=transport!(stream,guess,bath,dt,theta,chi,emission,scatter,sink)
        (;result,emission,hit=reused_calls[]>h,frozen=frozen_calls[]>n)
    end
    a=run()
    @test a.frozen && !a.hit
    b=run()
    @test b.hit && b.result==a.result && a.emission==b.emission==[11.]
    @test saved_passes[]==3 && sum(scatter_counts)==1
    for r in (a,b)
        x,p,seed=r.result
        for v in (x.energy,x.average,x.power_c,p.average,seed,r.emission)
            fill!(v,-100.)
        end
    end
    c=run()
    @test c.hit && c.result==((energy=[11.],average=[0.],power_c=[4.]),(average=[6.],),[5.5])
    @test c.emission==[11.]
    for extra in ((guess=[-0.],),(chi=[nextfloat(4.)],),(emission=[nextfloat(5.)],),
                  (scatter=[nextfloat(6.)],),(theta=1.,),(dt=nextfloat(3.),),(bath=nextfloat(2.),))
        @test !run(;extra...).hit
        @test run(;extra...).hit
        @test !run().hit
    end
    @test !run(stream=MockTransport(s.source,s.old,s.midpoint)).hit
    @test !run().hit
    s.source=nothing
    @test !run().hit
    s.old=copy(s.old)
    @test !run().hit
    @test run().hit
    @test !run(sink=Dict()).frozen
    @test !run(guess=view([0.],:)).frozen
    @test !run(guess=Float32[0.]).frozen
end
