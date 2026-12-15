using Test
include("../scripts/lw_chords.jl")

# At the surface of a uniform sphere I+ = S(1-exp(-2 tau mu)).
# Integrate the two moments in high precision to cover the thin limit.
function exact_surface(tau)
    a=2big(tau)
    u=exp(-a)
    Float64.(((1-(1-u)/a)/2, (1/2-(1-(1+a)*u)/a^2)/2))
end

@testset "spherical angular quadrature" begin
    for tau in (1e-12,1e-4,1.,10.,100.)
        J,H=exact_surface(tau)
        for r in ([0.,1.],[0.,1e-10,1e-5,.01,.1,.5,.99,1.])
            n=length(r)-1
            m=LWChords.moments(r,fill(tau,n),ones(n),64)
            # A unit intensity sphere has a positive outward dipole,
            # including a first shell far below angular grid spacing.
            @test all(x->0<x<1,m.h)
            @test isapprox(m.J[end],J;rtol=1e-12)
            @test isapprox(m.H[end],H;rtol=1e-12)
            if tau==1e-12
                for j in 2:n
                    x=r[j]
                    h=(2x/3)/(1+(1-x^2)*atanh(x)/x)
                    # The longest chord has optical depth 2 tau.
                    @test isapprox(m.h[j-1],h;rtol=2tau)
                end
            end
        end
    end
end
