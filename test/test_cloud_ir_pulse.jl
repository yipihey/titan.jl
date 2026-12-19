# Characterize the existing flux constraint and separately require accuracy
# of the initial time-dependent pressure force. Update the characterization
# when the closure changes, keeping the zero-excess transport target.
using Test
include("../scripts/cloud_ir_momentum.jl")
@testset "Uniform bath with a compact radiation perturbation" begin
    for τ in (1e-4,1e-7,1e-10)
        for n in (8,16,32,64,128)
            p = pulse_sample(n,τ)
            # At R/4 the centered derivative of the quartic differs
            # by 4/(3n²). The dual volume adds 16/(3n²)
            # to the denominator. Subtracting adjacent pressures at
            # bath scale costs O(n) roundoff after normalization.
            q = 4/(3n^2)
            @test isapprox(p.momentum,(1-q)/(1+4q);atol=16n*eps(),rtol=0)
            @test abs(p.tied_flux) <= 16n*eps()
        end
        for n in (8,32,128), steps in (1,8,64)
            d = pulse_decay(n,τ,steps)
            # Scale each residual to a unit bath field. Roundoff in
            # the absorption recurrence accumulates over the steps.
            @test d.energy <= 16eps()
            @test d.flux <= 16eps()
            @test isapprox(d.retained,(1+τ/steps)^(-steps);atol=16steps*eps(),rtol=0)
            @test d.retained > d.exact
        end
    end
end


@testset "Angular closure of the untied grey pulse" begin
    # Constant Eddington factor 1/3 gives a damped spherical wave.
    # This checks convergence to that closure, whose negative excess
    # conflicts with the nonnegative characteristic solution.
    τ = 1e-7
    limit = -(4/9)*exp(-τ/2)
    previous = Inf
    for n in (16,32,64,128)
        d = pulse_momentum(n,τ,4n)
        @test d.energy <= 16eps()
        @test d.flux <= 16eps()
        @test d.half < 0.
        @test abs(d.half-limit) < previous
        previous = abs(d.half-limit)
    end
end
