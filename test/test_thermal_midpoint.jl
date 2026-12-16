using Test, Titan, ForwardDiff
using Titan.Constants: DEFAULT_MG6_EDGES_EV
include("../scripts/thermal_midpoint.jl")

@testset "Planck interpolation of the non-IR midpoint" begin
    edges=collect(DEFAULT_MG6_EDGES_EV)
    function band(t)
        fractions=zeros(6)
        planck_group_fracs!(fractions,t,6,edges)
        fractions.*t^4
    end
    for a in (300.,2500.,10449.,37500.), b in (a,prevfloat(a),.9a,1.1a)
        w=planck_weights(a,b,edges)
        @test w[1]==.5
        @test all(x->0<=x<=1,w)
        # No radiation change if the two endpoint fields agree.
        @test all(x->x+(1-x)==1,w)
        if b==prevfloat(a)
            # No representable temperature lies between these endpoints.
            # The rounded arithmetic temperature equals one endpoint and
            # can move a Wien-tail integral by many ulps. In this case
            # test the intended fallback on the two energies directly.
            @test all(==(.5),w)
            continue
        end
        x,y,z=band(a),band((a+b)/2),band(b)
        for g in 2:6
            # Roundoff in two multiplications, the division and addition.
            scale=max(x[g],z[g])
            @test abs((1-w[g])*x[g]+w[g]*z[g]-y[g])<=16*eps(scale)
        end
    end
    a,b=10449.,9580.
    w=planck_weights(a,b,edges)
    # For a rapidly cooling gas, a linear energy midpoint can require
    # a negative endpoint. The exact thermal trajectory remains positive.
    initial,mid,final=(band(t)[5] for t in (a,(a+b)/2,b))
    @test 2mid<initial
    @test 0<(mid-(1-w[5])*initial)/w[5]
    @test (mid-(1-w[5])*initial)/w[5]≈final
    # Central differencing on a temperature scale. Allow cancellation
    # of nearby weights in addition to the O(h²) truncation error.
    h=cbrt(eps())*b
    for g in 2:6
        f(t)=planck_weights(a,t,edges)[g]
        ad=ForwardDiff.derivative(f,b)
        fd=(f(b+h)-f(b-h))/(2h)
        @test isapprox(ad,fd;rtol=1e-6,atol=64eps()/h)
    end
end
