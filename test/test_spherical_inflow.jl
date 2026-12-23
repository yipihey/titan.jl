module SphericalInflowTests
using Test
include(joinpath(@__DIR__,"..","scripts","spherical_inflow.jl"))
using .SphericalInflow: sample, quadratic

@testset "Spherical continuity on a graded annulus" begin
    for case in (:freefall,:wind,:front), dir in (-1,1), method in (:native,:centroid,:quadratic)
        a,b = (sample(case,n,dir;method) for n in (16,32))
        # Require asymptotic order within 1/4 on the two finest meshes.
        order = method==:quadratic ? 3 : 2
        @test abs(log2(a.peak/b.peak)-order)<0.25
        if case==:front
            @test abs(b.gain)<abs(a.gain)
        else
            # A power law on a geometric mesh produces identical relative
            # errors at every interior face. Allow roundoff in shell integrals.
            @test abs(b.gain)<256eps(Float64)
        end
    end
    # Independent spherical averages of 10-r² test the quadratic fit.
    r = [0.,0.5,1.,1.7,2.]
    q = [10-3*(b^5-a^5)/(5*(b^3-a^3)) for (a,b) in zip(r,r[2:end])]
    for u in (-1.,1.)
        @test quadratic(q,r,u,3,NaN) ≈ 9.
        @test quadratic([0.,1.,0.],r,u,u>0 ? 3 : 2,1.)==1.
    end
end
end
