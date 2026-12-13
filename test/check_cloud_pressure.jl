using Test
include("../scripts/abn02_pressure.jl")

@testset "Mass-conserving pressure diagnostic" begin
    @test_throws ErrorException pool_pressure([1.],[-1.])
    @test pool_pressure([4.,3.,2.],[3.,5.,1.]) == [4.,3.,2.]
    @test pool_pressure([4.,1.,3.],[1.,3.,1.]) == [4.,1.5,1.5]
    @test pool_pressure([2.,1.,6.],ones(3)) == fill(3.,3)
    rho = [3.,1.,4.]
    v = [2.,1.,2.]
    k = [4.,2.,1.]
    f,p,i = refit(rho,v,r->r .* k)
    @test f ≈ [3.,1.8,3.6]
    @test sum(v .* f) ≈ sum(v .* rho)
    @test p[2] ≈ p[3]
    @test i==2
end
