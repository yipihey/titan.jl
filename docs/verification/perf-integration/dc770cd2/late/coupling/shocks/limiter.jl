using Titan, Test, ForwardDiff
limit = Titan.Residuals._limit_kinetic_work
@testset "Bounded momentum candidate" begin
    # A face pair defines an affine gas heating rate as momentum varies.
    for left in (-2.,0.,3.), right in (-1.,0.,2.), flux in (-2.,0.,2.),
        fraction in (0.,0.25,0.5,0.75,1.), divergence in (-2.,0.,1.,128.)
        donor = flux >= 0 ? left : right
        candidate = left + fraction*(right-left)
        u = limit(left,right,candidate,flux,divergence)
        heat(v) = flux*(right-left)*((right+left)/2-v)-divergence
        @test min(donor,candidate) <= u <= max(donor,candidate)
        if heat(candidate) >= 0
            @test u == candidate
        elseif heat(donor) >= 0
            @test abs(heat(u)) <= eps(max(abs(heat(donor)),abs(heat(candidate)),1.))
        else
            @test heat(u) == max(heat(candidate),heat(donor))
        end
    end
    # Derivatives away from switching surfaces, including both flux signs.
    for sign in (-1.,1.)
        @test ForwardDiff.derivative(v->limit(0.,2.,v,sign,0.),1-0.25sign) == 1.
        @test ForwardDiff.derivative(v->limit(0.,2.,v,sign,0.),1+0.25sign) == 0.
        @test ForwardDiff.derivative(d->limit(0.,2.,1+0.25sign,sign,d),0.) == -0.5sign
    end
end
