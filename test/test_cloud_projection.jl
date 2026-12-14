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
    # Only coordinate 1 is positive. Costs (2+y)^2+4y^2+4y^2.
    d,lin = projected_fit(R,[1.,2.],JZ,Z,[1])
    @test d ≈ [-2/9,0.]
    @test lin ≈ [2+d[1],2d[1]]
    @test norm(lin)^2+norm(R)^2*d[1]^2 <= norm(R)^2
    # Scaling the whole residual system must not change the step.
    d1,l1 = projected_fit(x,w,A,B,[1])
    d2,l2 = projected_fit(7x,w,7A*U,B*U,[1])
    @test d1 ≈ d2
    @test l1 ≈ l2/7
    @test d1[2] == d2[2] == 0
    # A tiny derivative can allow a huge raw relative correction.
    # In this diagonal example the independent gas row still closes.
    J = [1. 0.;0. 1e-9]
    d,lin = projected_fit([1.,1.],ones(2),J,Matrix{Float64}(I,2,2),[2])
    @test d[1] ≈ -1.
    @test abs(d[2]) <= 1.
    @test lin[2] ≈ 1.
    for sign in (-1,1)
        # Negative d is restricted, positive d remains unchanged.
        fit = decreasing_fit([1.,sign*1.],ones(2),J,Matrix{Float64}(I,2,2),[2])
        @test fit.d[1] ≈ -1.
        @test fit.rounds==fit.count==Int(sign>0)
        @test sign>0 ? abs(fit.d[2])<=0.5 : fit.d[2]≈1e9
    end
    # The normal equation for the penalized minimizer implies
    # ||P*y||² = (A*y)'b - ||A*y||² <= ||b||²/4.
    @test decreasing_fit([1.],[1.],ones(1,1),ones(1,1),[1]).d[1] ≈ -0.5
end
