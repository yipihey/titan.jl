using Test
include("../scripts/cloud_h2_proposal.jl")

@testset "H₂ proposal at the TR-BDF2 stages" begin
    g = 2-sqrt(2.0)
    rtol = 0.005
    proposal(x) = molecular_proposal(x(0),x(g),x(1),g,rtol)
    @test iszero(proposal(t->0.1).indicator)
    @test_throws DomainError proposal(t->NaN)
    @test_throws DomainError proposal(t->-0.1)
    @test_throws DomainError proposal(t->1.1)
    for sign in (-1,1)
        # Linear abundance and quadratic shifted log abundance.
        x = t->0.25+sign*0.1t
        @test proposal(x).affine ≈ 0.5*(0.1/(x(1)+0.05))^2
        z = t->0.3*exp(sign*(0.1t+0.2t^2))-0.05
        e = proposal(z)
        @test e.trend ≈ 0.2*(0.5/0.3)^2
        @test e.indicator ≈ (1-g)/3*e.trend/rtol
        @test iszero(proposal(t->0.3*exp(sign*(0.5t-0.2t^2))-0.05).trend)
        @test iszero(proposal(t->0.25+sign*t*(1-t)).trend)
    end
end
