module RadiationWorkTest
# Isolate the power crossing one face in a grey isothermal sphere.
# Hold F=0. The difference of moving and static rows eliminates the
# fixed emission and absorption. A grey bath has no bin-edge term.
using Test, Titan
include("../scripts/background_balance.jl")

function face_energy_test(τ, velocity, fraction, weight)
    n = 8
    (;st,cfg,bc,E,radius) = bath_state(n,τ,0.,false)
    st.E[1,velocity>0 ? 1 : 2] *= fraction
    L = EqLayout(cfg)
    dt = radius/C_LIGHT
    δ = zeros(L.neqn*(n+1))
    function rows(v)
        st.u[2] = v
        R = similar(δ)
        residual!(R,δ,st,build_old_stage(st,cfg),compute_scales(st,cfg;dt),cfg,bc,L,dt,1.)
        R[idx_E(L,1):L.neqn:n*L.neqn]
    end
    rest = rows(0.)
    moving = rows(velocity)
    scale = 4π*st.r[2]^2 * velocity * E
    profile = (moving-rest)/scale
    # Both states have a flat or locally minimal donor. Van Leer
    # advection contributes fraction, pressure contributes fraction/3
    # in the fully tied limit. The untied pressure uses the opposite
    # shell mass, with a 1:7 volume ratio and equal densities.
    left, right = st.E[1,1]/E, st.E[1,2]/E
    centred = (7left+right)/8
    expected = fraction + ((1-weight)*centred + weight*fraction)/3
    # Subtracting the large static source at high opacity costs digits.
    # Bound rounding of both residuals and the analytic spherical factors
    # in units of the larger unnormalised power on either side.
    bound = 32eps(max(abs(scale),maximum(abs,rest),maximum(abs,moving)))/abs(scale)
    (;τ,velocity,fraction,expected,profile,bound)
end

@testset "Radiation pressure work through an interior face" begin
    # Midpoint of the default quintic ramp at optical depth 0.55.
    for (τ, weight) in ((1e-8,1.),(16.,0.),(4.4,0.5)), v in (-1e5,1e5), fraction in (1.,1e-3,1e-6)
        p = face_energy_test(τ,v,fraction,weight)
        @test p.profile[1] ≈ p.expected atol=p.bound rtol=0
        @test p.profile[2] ≈ -p.expected atol=p.bound rtol=0
        @test all(iszero,p.profile[3:end])
        @test abs(sum(p.profile)) <= 2p.bound
    end
end

using ForwardDiff
using Titan.Residuals: _work_pressure
@testset "One-sided radiation work and tangent" begin
    # Unequal masses 1,3. The centred pressure is (3*2+6)/4 = 3.
    for u in (-2.,0.,2.), t in (0.,0.5,1.)
        donor = u < 0 ? 6. : 2.
        p = (1-t)*3+t*donor
        work(x) = x[3]*_work_pressure(x[1],x[2],1.,3.,x[3],x[4])
        x = [2.,6.,u,t]
        @test work(x) == u*p
        # u=0 uses the outward derivative.
        # Here t is the weight itself, independent of its optical-depth ramp.
        @test ForwardDiff.gradient(work,x) ==
             [u*((1-t)*0.75+t*(u>=0)), u*((1-t)*0.25+t*(u<0)), p, u*(donor-3)]
    end
end
end
