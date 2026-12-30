# Only for the isolated optical_geometry.patch checkout.
using Test, Titan, ForwardDiff
using Titan.Residuals: _optical_flux_over_c, _thin_flux_over_c, _resid_ws, _face_tie
include(joinpath(pkgdir(Titan),"scripts","background_balance.jl"))

const bands = [0.7551,11.2]
@testset "Stationary beam plus isotropic background" begin
    for q in (0.,0.1,0.77,0.999999), beam in (0.,1.,100.), bath in (0.01,1.,100.)
        r = [q,1.,2.]
        h = beam/(beam+bath)
        energy = bath+3*beam/(1+q+q*q)
        flux(x) = _optical_flux_over_c(x,energy,4.,r,2,2,true,bands)
        @test flux(h) ≈ beam
        @test ForwardDiff.derivative(flux,h) ≈ energy/(1+h*(3/(1+q+q*q)-1))^2
        @test flux(-h) == _thin_flux_over_c(-h,energy,4.)
        for (sph,g,edges) in ((false,2,bands),(true,1,bands),(true,2,[1.,2.]))
            @test _optical_flux_over_c(h,energy,4.,r,2,g,sph,edges)==h*energy
        end
    end
end

# Uniform bright sphere of radius d inside a transparent shell [q,1].
# Direct angular integrals give J=(1-mu_min)/2 and H=d²/4 at r=1.
@testset "Finite angular extent" begin
    for q in (0.77,0.9,0.99), fraction in (0.01,0.5,1.)
        d = fraction*q
        jface = (1-sqrt(1-d^2))/2
        exact = d^2/4
        jbar = (1-((1-d^2)^1.5-(q^2-d^2)^1.5)/(1-q^3))/2
        h = exact/jface
        old = _thin_flux_over_c(h,jbar,0.)
        trial = _optical_flux_over_c(h,jbar,0.,[q,1.],2,2,true,bands)
        @test abs(trial-exact)<abs(old-exact)
        println("disk,",q,",",fraction,",",old/exact-1,",",trial/exact-1)
    end
end

function assembled()
    n = 32
    (;st,cfg,bc) = bath_state(n,0.01,0.,false;edges=bands)
    st.T .= 6000.
    st.E[2,:] .= 1.
    L = EqLayout(cfg)
    delta = zeros(L.neqn*(n+1))
    R = similar(delta)
    dt = st.r[end]/C_LIGHT
    old = build_old_stage(st,cfg)
    residual!(R,delta,st,old,compute_scales(st,cfg;dt),cfg,bc,L,dt,1.)
    w = _resid_ws(Float64,n,L.ng,L.ns,st.nnuc)
    for j in 3:n
        h = w.h_edd[2,j]
        @test h>0
        @test _face_tie(w,2,j,cfg.radiation)==1
        a,b = st.r[j-1],st.r[j]
        factor = (3*b^2)/(a^2+a*b+b^2)
        expected = h/(1+h*(factor-1))
        @test -R[(j-1)*L.neqn+idx_F(L,2)]/(4π*b^2) ≈ expected
    end
    # Inject an interior optical flux. At zero velocity its energy
    # contribution must have opposite signs in the two adjacent shells.
    face = 16
    st.F[2,face] = C_LIGHT/4
    changed = similar(R)
    residual!(changed,delta,st,build_old_stage(st,cfg),compute_scales(st,cfg;dt),cfg,bc,L,dt,1.)
    power = 4π*st.r[face]^2*st.F[2,face]
    for k in 1:n
        i = (k-1)*L.neqn + idx_E(L,2)
        @test (changed[i]-R[i])/power ≈ (k==face-1 ? 1 : k==face ? -1 : 0)
    end
    R
end

@testset "Assembled optical VEF" begin
    single = assembled()
    # Exercise chunk assembly serially in this one-use process.
    @eval Titan.Residuals _resid_nchunks(::Type{Float64}, nz::Int) = 2
    chunked = Base.invokelatest(assembled)
    @test single ≈ chunked
end
