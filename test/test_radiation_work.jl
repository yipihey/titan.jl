module RadiationWorkTest
# Isolate the power crossing one face in a grey isothermal sphere.
# Hold F=0. The difference of moving and static rows eliminates the
# fixed emission and absorption. A grey bath has no bin-edge term.
using Test, Titan
include("../scripts/background_balance.jl")

function face_energy_test(τ, velocity, fraction, weight; linear=false)
    n = 8
    (;st,cfg,bc,E,radius) = bath_state(n,τ,0.,false)
    j = linear ? 1+n÷2 : 2
    if linear
        # The exact face energy at R/2 is E in either flow direction.
        for k in 1:n
            st.E[1,k] = E*(0.5+(k-0.5)/n)
        end
    else
        st.E[1,velocity>0 ? 1 : 2] *= fraction
    end
    L = EqLayout(cfg)
    dt = radius/C_LIGHT
    δ = zeros(L.neqn*(n+1))
    function rows(v)
        st.u[j] = v
        R = similar(δ)
        residual!(R,δ,st,build_old_stage(st,cfg),compute_scales(st,cfg;dt),cfg,bc,L,dt,1.)
        R[idx_E(L,1):L.neqn:n*L.neqn]
    end
    rest = rows(0.)
    moving = rows(velocity)
    scale = 4π*st.r[j]^2 * velocity * E
    profile = (moving-rest)/scale
    # The piecewise constant tests have a flat or locally minimal donor. Van Leer
    # advection contributes fraction, pressure contributes fraction/3
    # in the fully tied limit. The untied pressure uses the opposite
    # shell mass, with a 1:7 volume ratio and equal densities.
    left, right = st.E[1,1]/E, st.E[1,2]/E
    centred = (7left+right)/8
    expected = linear ? 4/3 : fraction + ((1-weight)*centred + weight*fraction)/3
    # Subtracting the large static source at high opacity costs digits.
    # Bound rounding of both residuals and the analytic spherical factors
    # in units of the larger unnormalised power on either side.
    bound = 32eps(max(abs(scale),maximum(abs,rest),maximum(abs,moving)))/abs(scale)
    (;τ,velocity,fraction,expected,profile,bound)
end

@testset "Radiation pressure work through an interior face" begin
    for u in (-1e5,1e5)
        p = face_energy_test(1e-8,u,1.,1.;linear=true)
        @test p.profile[4] ≈ p.expected atol=p.bound rtol=0
        @test p.profile[5] ≈ -p.expected atol=p.bound rtol=0
        @test abs(sum(p.profile)) <= 2p.bound
    end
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
using Titan.Residuals: _work_pressure, _donor_pressure, _radiation_face_energy
@testset "One-sided radiation work and tangent" begin
    # Unequal masses 1,3. The centred pressure is (3*2+6)/4 = 3.
    for u in (-2.,0.,2.), t in (0.,0.5,1.)
        donor = u < 0 ? 6. : 2.
        p = (1-t)*3+t*donor
        function work(x)
            pd = _donor_pressure(x[1],x[2],1.,x[3],1.)
            x[3]*_work_pressure(x[1],x[2],1.,3.,pd,x[4])
        end
        x = [2.,6.,u,t]
        @test work(x) == u*p
        # u=0 uses the outward derivative.
        # Here t is the weight itself, independent of its optical-depth ramp.
        @test ForwardDiff.gradient(work,x) ==
             [u*((1-t)*0.75+t*(u>=0)), u*((1-t)*0.25+t*(u<0)), p, u*(donor-3)]
    end
end

@testset "Bounded energy on a stretched grid" begin
    r = [0.,1.,5.,6.]
    rc = [0.5,3.,5.5]
    # Unbounded extrapolation would change the sign for a wide donor.
    for (u,j,E) in ((1.,3,[10.,1.,0.01]),(-1.,2,[0.01,1.,10.]))
        @test Titan.MeshMotion.vanleer_face(E,r,rc,u,j,3) < 0
        face(q) = _radiation_face_energy(q,r,rc,u,j,3)
        @test face(E) == 0.01
        @test ForwardDiff.gradient(face,E) == (u>0 ? [0.,0.,1.] : [1.,0.,0.])
        @test face(rc) == r[j]
        @test face(fill(2.,3)) == 2.
    end
    @test _donor_pressure(0.3,0.4,2.,1.,10.) == 1.5
    @test _donor_pressure(0.3,0.4,2.,-1.,10.) == 8.
end
end
