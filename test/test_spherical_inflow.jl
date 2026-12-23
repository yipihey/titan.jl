module SphericalInflowTests
using Test
include(joinpath(@__DIR__,"..","scripts","spherical_inflow.jl"))
using .SphericalInflow: sample, quadratic, balance, WIDTH

@testset "Static pressure and infinitesimal gravitational work" begin
    for p in (0,1.5,2), dir in (-1,1), method in (:native,:centered,:quadratic,:exact)
        states = [balance(p,n,dir,method) for n in (1,2,4,8,16,32)]
        for s in states
            t = 2cosh(WIDTH/s.n)
            if p==2
                # m∝r gives constant nodal potential and jump=G*M/r.
                @test abs(s.correction-s.flux_error) < 64eps()
                # Subtract the exact volume means of P∝1/r².
                @test abs(s.support-(3/(1+t)-1)) < 64eps()*(s.n/WIDTH)^2
            elseif p==0
                @test s.flux_error==0
                # For uniform density, jump/gL=t²−1−t, H/L=(t²−1)/3.
                @test abs(s.correction-(3*(1-t/(t^2-1))-1)) < 64eps()*s.n/WIDTH
            end
        end
        a,b = states[end-1:end]
        @test abs(log2(a.support/b.support)-2)<0.01
        if p!=0 && method!=:exact
            order = method==:quadratic ? 3 : 2
            @test abs(log2(abs(a.flux_error/b.flux_error))-order)<0.1
        end
    end
end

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
