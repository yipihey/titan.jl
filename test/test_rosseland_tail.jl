using Test, Titan, ForwardDiff
using Titan.MultigroupRad: _x4_over_expm1, planck_dB_group_fracs!
@testset "Rosseland derivative at the Wien edge" begin
    # Actual edge and tangent from the rejected first solve at cloud step 148.
    for x in (1e-8,1e-4,0.99,1.,5.,37.,380.,698.9857339642834,700.),
        dx in (1.,107948.93603509305,-1e30)
        y = _x4_over_expm1(ForwardDiff.Dual(x,dx))
        b = BigFloat(x)
        ref = b^4/expm1(b)
        slope = ref*(4/b-exp(b)/expm1(b))*dx
        # Roundoff allowance for the product, two elementary functions,
        # division and subtraction in the derivative.
        @test ForwardDiff.value(y) ≈ Float64(ref) rtol=16eps()
        @test ForwardDiff.partials(y,1) ≈ Float64(slope) rtol=16eps()
    end
    @test iszero(_x4_over_expm1(0.))
    @test iszero(_x4_over_expm1(Inf))
    T = ForwardDiff.Dual(408.19831511150267,-63040.73411869657)
    edges = [0.754,11.2,13.6,24.5873888,54.4]
    w = planck_dB_group_fracs!(zeros(typeof(T),6),T,6,edges)
    @test all(x->isfinite(ForwardDiff.partials(x,1)),w)
    @test all(x->ForwardDiff.value(x)>=0,w)
    @test ForwardDiff.value(sum(w)) ≈ 1 rtol=4eps()
    @test abs(ForwardDiff.partials(sum(w),1)) <= 6eps()*sum(abs(ForwardDiff.partials(x,1)) for x in w)
end
