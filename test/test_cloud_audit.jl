module CloudAuditChecks
using Test
include("../scripts/initial_bath.jl")

@testset "Controlled cloud comparison" begin
    s = Titan.ABN02.production(:z19;nz=12).st
    other = deepcopy(s)
    @test isnothing(initial_difference(s,other,nothing))
    other.F[1,2] += 1
    @test_throws ErrorException initial_difference(s,other,nothing)
    @test_throws ErrorException initial_difference(s,other,:h2_pops)
    @test initial_difference(s,other,:F).max_abs == 1
    other.T[1] = nextfloat(other.T[1])
    @test_throws ErrorException initial_difference(s,other,:F)
    @test_throws ErrorException initial_difference(s,s,:T)
    other = deepcopy(s)
    other.F[1,2] = NaN
    @test_throws ErrorException initial_difference(s,other,:F)
    a = (;h2_pops=[1. 0.;0. 1.],rho=s.rho)
    b = (;h2_pops=[0.75 0.;0.25 1.],rho=s.rho)
    @test initial_difference(a,b,:h2_pops).max_column_L1 == 0.5
end
end
