using Test
include("../scripts/cloud_ir_reconstruction.jl")

@testset "Prescribed smooth source" begin
    # Independent high precision integral via incomplete gamma.
    setprecision(256) do
        for d in (1e-8,0.01,0.25,prevfloat(1.),1.,nextfloat(1.),2.,10.,100.,1e10)
            x = BigFloat(d)
            for (k,m) in enumerate(moments4(d))
                ref = factorial(k)/x^k*(1-exp(-x)*sum(x^i/factorial(i) for i in 0:k))
                # Four integrations by parts near unity can amplify
                # Float64 roundoff. Check well beyond output precision.
                @test isapprox(m,Float64(ref);rtol=256eps())
            end
            @test iszero(exit_offset(0.,ntuple(_->1.,5),d))
        end
    end
    for a in (128.,1024.,2.0^20,2.0^38), n in (16,32,64,128,256)
        orig = sphere_flux(n,a)
        probe = smooth_flux(n,a)
        @test abs(probe.ratio-1)<abs(orig.ratio-1)
        @test probe.defect < 8n*eps() # sums over n impact annuli
        if orig.tau >= 64
            # exp(-64) is already below machine epsilon.
            @test isapprox(orig.measured,orig.jump;rtol=8n*eps())
        end
    end
end
