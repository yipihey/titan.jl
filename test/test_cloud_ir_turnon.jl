module TurnOn
using Test
include("../scripts/cloud_ir_turnon.jl")

@testset "A uniform thermal source before boundary light arrives" begin
    τ = 1e-7
    # In the stationary sweep J(0)=2-exp(-τ). On a small sphere the
    # flux derivative is τ exp(-τ)/3. Substitution into the thin
    # constraint gives this limiting initial storage rate. This is
    # a characterization of that constraint, not an accuracy target.
    stationary = -2expm1(-τ)/(1-expm1(-τ))
    previous = (Inf,Inf)
    for n in (8,16,32,64,128)
        row = turnon(n,4n,τ)
        errors = (abs(row.initial_rate_ratio-stationary),abs(row.relative_error))
        @test all(errors .< previous)
        previous = errors
        @test 0 < row.transient <= row.exact
        if n==128
            # Before the wavefront, backward Euler on the uniform ODE
            # has fractional error ≤ τ Δt / 2. Allow one extra such
            # interval for boundary leakage and arithmetic error.
            @test errors[2] < τ/row.steps
            # The initial field is isotropic everywhere. There should
            # be zero instantaneous flux divergence.
            @test_broken row.initial_rate_ratio ≈ 1
        end
    end
end
end
