using Test
include("../scripts/cloud_ray.jl")

@testset "Central ray with fixed incident intensity" begin
    # The sphere is uniform, so all incident directions at its centre
    # have the same path length. Compare to the analytic slab solution
    # in extended precision, including tiny escape probabilities.
    for tau in (0.,1e-30,1e-12,0.5,1.,10.,100.,1000.)
        for (J,S) in ((1.,0.),(0.,1.),(1.,1.),(1.,1e-20))
            x = ray_segment(J,S,tau)
            exact = BigFloat(S)*(-expm1(-BigFloat(tau))) + BigFloat(J)*exp(-BigFloat(tau))
            # Two exponentials, two products and one addition.
            @test x.outgoing ≈ Float64(exact) rtol=5eps()
            @test x.removed ≈ Float64(J*(-expm1(-BigFloat(tau)))) rtol=2eps()
            y = ray_segment(ray_segment(J,S,tau/2).outgoing,S,tau/2)
            @test x.outgoing ≈ y.outgoing rtol=10eps()
        end
        # Pure thermal source with S=T^4. The temperature response
        # relative to equilibrium is the absorbed fraction. It remains
        # measurable when direct subtraction of the intensities fails.
        for h in (2.0^-12,2.0^-13,2.0^-14)
            function probe(t)
                z = ray_segment(1.,t^4,tau)
                (;z...,emitted=t^4*tau,absorbed=tau,line=0.)
            end
            d = ray_derivative(probe(1-h),probe(1+h),h)
            # A centred difference on T^4 at T=1 gives 4(1+h²).
            # Roundoff in a difference is amplified by 1/h.
            @test d.formal ≈ 4(1+h^2)*(-expm1(-tau)) rtol=4eps()/h
            @test d.continuum ≈ 4(1+h^2)*tau rtol=4eps()/h
            @test d.extra_line == 0
        end
    end
    @test_throws ErrorException ray_segment(1.,1.,-1.)
    @test_throws ErrorException ray_segment(1.,1.,NaN)
end
