using Titan, Test
using Titan.H2Lines: _weights

@testset "Transfer weights near transparency and weak gain" begin
    @test _weights(0.) == _weights(-0.) == (1.,1.,0.5)
    # Independent exponential reference. At the smallest depth here,
    # resolving 1-q still leaves more than 110 significant bits.
    setprecision(BigFloat,256) do
        depths = [exp10.(range(-40,log10(1/16),length=101)); collect(1:256)./(16*256);
                  prevfloat(1/16); nextfloat(1/16)]
        for s in (-1,1), depth in depths
            t = BigFloat(s*depth)
            q = -expm1(-t)/t
            e0,q0,w0 = Float64.((exp(-t),q,(1-q)/t))
            e1,q1,w1 = _weights(Float64(t))
            @test e1 ≈ e0 rtol=2eps()
            @test q1 ≈ q0 rtol=2eps()
            # Series error in w at 1/16 is below 4e-19 absolute.
            # The direct subtraction beyond it loses up to six bits.
            @test w1 ≈ w0 rtol=(depth < 1/16 ? 8 : 128)*eps()
        end
    end
end
