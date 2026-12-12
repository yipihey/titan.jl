using Test
include("../scripts/bath_depths.jl")
@testset "Continuum optical path bounds" begin
    a = sightlines([0.,3.],[2.])
    @test a.diameter == a.upper == 12.
    @test a.means == [3.]
    b = sightlines([0.,3.,5.],[0.,1.])
    @test b.diameter == 4.
    @test b.upper == 8.  # tangent chord through the hollow shell
    @test b.means == [2.,1.]
    @test_throws ErrorException sightlines([1.,2.],[1.])
    @test_throws ErrorException sightlines([0.,2.],[-1.])
end
