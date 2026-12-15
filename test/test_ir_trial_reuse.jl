# Include after the pinned driver and the trial specialization.
using Test, ForwardDiff

@testset "IR sweep reuse on identical scalar trials" begin
    s=Stream([0.,0.17,0.41,1.],8)
    other=Stream([0.,0.17,0.41,1.],8)
    x=(E=[1.2,0.9,1.01], bath=1., dt=0.1/C_LIGHT, theta=0.5,
       chi=fill(0.03,3), q=[0.01,0.02,0.03], sigma=fill(0.001,3))
    function evaluate(s,x;reference=false,sink=nothing)
        q=copy(x.q)
        args=(s,x.E,x.bath,x.dt,x.theta,x.chi,q,x.sigma,sink)
        f,p=reference ? invoke(transport!,NTuple{9,Any},args...) : transport!(args...)
        (copy(f.average),copy(f.energy),copy(f.power_c),copy(p.average),copy(p.terminal),q)
    end
    function pair(x)
        expected=evaluate(other,x;reference=true)
        @test isequal(evaluate(s,x),expected)
        hits=s.scratch[IRTrialMemo].hits
        @test isequal(evaluate(s,deepcopy(x)),expected)
        @test s.scratch[IRTrialMemo].hits==hits+1
    end
    pair(x)
    m=s.scratch[IRTrialMemo]
    @test m.requests==2 && m.hits==1 && s.calls==2
    # Every individual change invalidates the previous output even if
    # the resulting rounded intensity happens to be unchanged.
    for k in (:E,:chi,:q,:sigma,:bath,:dt)
        y=deepcopy(x)
        a=getproperty(y,k)
        if a isa AbstractVector
            a[2]=nextfloat(a[2])
        else
            y=merge(y,NamedTuple{(k,)}((nextfloat(a),)))
        end
        start=m.hits
        pair(y)
        pair(x)
        @test m.hits==start+2
    end
    # No history requests or AD sweeps may hit or overwrite the entry.
    count=m.requests
    @test isequal(evaluate(s,x;sink=Dict{Symbol,Any}()),evaluate(other,x;sink=Dict{Symbol,Any}()))
    function jacobian(s)
        ForwardDiff.jacobian(x.q) do u
            a=merge(x,(;q=u,chi=x.chi.+zero(first(u)),sigma=x.sigma.+zero(first(u))))
            evaluate(s,a)[3]
        end
    end
    @test isequal(jacobian(s),jacobian(other))
    @test m.requests==count
    before=m.hits
    @test isequal(evaluate(s,x),evaluate(other,x;reference=true))
    @test m.hits==before+1
    # Replace the angular source on both streams at unchanged dt.
    for stream in (s,other)
        field=CT.Field(stream.geometry.disk)
        CT.advance!(field,stream.old,stream.geometry.disk,x.chi,x.q,0.1,x.bath;
                    projection=Val(:moment))
        stream.old=field
        stream.source=nothing
    end
    pair(x)
    @test m.hits==before+2
    bad=merge(x,(;chi=fill(-1.,3)))
    @test_throws ArgumentError evaluate(s,bad)
    @test isnothing(m.source)
    pair(x)
    @test m.hits==before+3
end
