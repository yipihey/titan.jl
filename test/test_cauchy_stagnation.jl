module CauchyStagnationTests
using Test
using Titan.NewtonKrylov: _rescue_limit, _cauchy_streak

@testset "Cauchy stagnation uses the rescue residual cap" begin
    for tol in (1e-6,1e-12)
        cap = _rescue_limit(tol)
        @test cap == (tol == 1e-6 ? 5e-7 : 1e-10)
        for residual in (nextfloat(cap), 8.826530386799769e-6, 1e-3)
            first = _cauchy_streak(0,true,1e-18,residual,tol)
            @test first == 1
            @test _cauchy_streak(first,true,1e-18,residual,tol) == 2
            @test _cauchy_streak(first,false,1e-18,residual,tol) == 0
            @test _cauchy_streak(first,true,1e-9,residual,tol) == 0
            @test _cauchy_streak(first,true,1e-18,cap,tol) == 0
        end
    end
end
end
