using Test, Titan

@testset "Cauchy descent when Armijo reduction rounds away" begin
    accept = Titan.NewtonKrylov._cauchy_decreases
    # Run 55, step 34, BDF stage, iteration 8. All twelve candidate
    # step lengths had the same residual norm as the current state.
    m = 9.477898865199422e-7
    drop = 2.3732383174504873e-32
    @test 0.5*m^2 - drop == 0.5*m^2
    @test !accept(m,m,drop)
    @test accept(m,prevfloat(m),drop)
    @test !accept(m,nextfloat(m),drop)
    @test !accept(m,NaN,drop)
    # For a representable drop, retain the original sufficient decrease test.
    @test accept(2.0,1.0,1.5)
    @test !accept(2.0,1.0,1.75)
end
