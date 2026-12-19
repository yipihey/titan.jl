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
using Titan.Residuals: _work_pressure, _thin_work_pressure, _radiation_face_energy
@testset "Pressure at a shared face and tangent" begin
    # Angular samples at radii 1,5. The face at 2 has weights 3/4,1/4.
    # The independent energy argument has already been reconstructed.
    function pressure(x)
        thin = _thin_work_pressure(x[1],x[2],1.,2.,5.,x[3])
        _work_pressure(2.,6.,1.,3.,thin,x[4])
    end
    for t in (0.,0.5,1.)
        x = [0.25,0.75,8.,t]
        @test pressure(x) == 3.
        @test ForwardDiff.gradient(pressure,x) == [6t,2t,0.375t,0.]
        x[3] = 4.
        @test pressure(x) == (1-t)*3+t*1.5
        @test ForwardDiff.gradient(pressure,x) == [3t,t,0.375t,-1.5]
    end
    # Rescaling the radial coordinate must not change the angular factor.
    @test ForwardDiff.derivative(a->_thin_work_pressure(0.25,0.75,a,2a,5a,8.),1.) == 0
end

include("../scripts/streaming_work.jl")
@testset "Streaming pressure in both flow directions" begin
    for source in (0.,0.5), u in (-1.,1.)
        coarse = streaming_work(128,u,source)
        fine = streaming_work(256,u,source)
        @test fine.pressure ≈ fine.prediction rtol=2eps()
        # A second-order discretization reduces error by four. Require
        # at least three to distinguish first order on these finite grids.
        @test 3abs(fine.error) < abs(coarse.error)
        @test 0 < fine.pressure <= fine.face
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
end
end
