using Test
include("../scripts/cloud_eddy_time.jl")

@testset "Exact eddy speeds on a fixed background" begin
    # Includes repeated roots, a stable positive root, and finite
    # contact with zero for both real and complex conjugate roots.
    for t in (0.01,0.5,1.,2.,10.)
        @test exact_speed(2.,t,0.,0.,1.) ≈ 2/(1+2t)
        @test exact_speed(0.,t,1.,0.,1.) ≈ tanh(t)
        @test exact_speed(1.,t,1.,0.,1.) == 1.
        @test exact_speed(1.,t,-1.,2.,1.) ≈ max(0.,2/(1+2t)-1)
        @test exact_speed(1.,t,-1.,0.,1.) ≈ (t < π/4 ? tan(π/4-t) : 0.)
        @test exact_speed(0.,t,-1.,0.,1.) == 0.
        @test exact_speed(1.,t,-2.,3.,1.) ≈ max(0.,(4-3exp(t))/(3exp(t)-2))
    end
    for w in (0.,1.,3.), dt in (0.01,1.,10.), a in (-1.,0.,1.), θ in (0.5,1.)
        trial = stage_speed(w,dt,θ,a,1.,1.)
        v = θ*trial+(1-θ)*w
        r = trial-w-dt*(a-v-v^2)
        # Residual evaluated after rounding the positive quadratic root
        # and assembling the three source terms in a different order.
        scale = trial+w+dt*(abs(a)+v+v^2)
        @test trial >= 0 && (trial == 0 ? r >= 0 : abs(r) <= 16eps()*scale)
    end
end
