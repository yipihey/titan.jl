# Local algebra of the offline Krylov projection, with no solver hooks.
using Test
include(joinpath(@__DIR__,"..","scripts","cloud_krylov_projection.jl"))

@testset "Full merit on constrained search directions" begin
    # Fix component 2. Its equation still responds to the first variable.
    # Minimize (2+y)^2 + 4y^2. Omitting the second equation gives y=-2.
    Z = reshape([1.,0.],2,1)
    JZ = reshape([1.,1.],2,1)
    R = [2.,0.]
    direction,residual = least_squares(R,[1.,2.],JZ,Z)
    @test direction ≈ [-0.4,0.]
    @test iszero(direction[2])
    @test residual ≈ sqrt(3.2)
    @test residual < norm(R)
    @test first(least_squares(R,[1.,0.],JZ,Z)) ≈ [-2.,0.]
    # A nonsingular change of basis leaves the solution unchanged.
    A = [1. 0.; 2. 1.; 1. 1.]
    B = [1. 0.; 0. 0.; 0. 1.]
    U = [1. 1.; 0. 1.]
    x = [2.,-1.,3.]
    w = [1.,2.,0.5]
    d1,r1 = least_squares(x,w,A,B)
    d2,r2 = least_squares(x,w,A*U,B*U)
    @test d1 ≈ d2
    @test r1 ≈ r2
    @test d1[2]==d2[2]==0.
    @test r1 ≈ norm(w.*(x+A*d1[[1,3]]))
end
