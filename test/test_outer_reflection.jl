module OuterReflection
using Titan, Test, ForwardDiff
using Titan.BezierVEF: bezier_eddfac!, _mirror_incident, GL8_MU, GL8_W

function moments(r, chi, source; spherical=false, outer_reflect=true, kw...)
    f, h = similar(source), similar(r)
    g = bezier_eddfac!(f, h, r, chi, source; spherical, outer_reflect, kw...)
    (;f, h, g...)
end

@testset "Returning intensity at a mirror" begin
    # Two layers with equal optical depths and piecewise constant
    # sources. The four path segments emit in the order 5, 2, 2, 5.
    s = [2., 5.]
    for tau in (1e-25, 1e-9, 0.3, 3., 1e3)
        t = exp(-tau)
        ray = _mirror_incident(_ -> tau, 1:2, s, s, s, true, 0.)
        expected = (5 + 2*t + 2*t^2 + 5*t^3)/(1 + t + t^2 + t^3)
        @test isapprox(ray, expected; rtol=32eps())
    end
end

@testset "Closed isotropic radiation and transparent cells" begin
    # The tolerances cover the short sweeps and angular sums at roundoff.
    for spherical in (false, true), r0 in (0., 1.), tau in (0., 1e-22, 0.4, 1e3)
        r = r0 .+ [0., 0.5, 1.5, 2.]
        z = moments(r, fill(tau,3), fill(7.,3); spherical, I_out=37.)
        @test maximum(abs, z.f .- 1/3) <= 64eps()
        @test maximum(abs, z.h) <= 64eps()
        @test abs(z.g_out - 0.5) <= 64eps()
    end
end

@testset "One reflecting wall, one illuminating wall" begin
    # A constant source attenuates excess incident light over distances
    # x and 2L-x. Check the angle dependence, including the sign of H.
    r = [0., 0.2, 0.6, 1.]
    I(x, mu) = 2 + 6exp(-0.25*x/mu)
    M(x, n) = sum(w*mu^n*(I(x,mu) + (-1)^n*I(2-x,mu)) for (w,mu) in zip(GL8_W, GL8_MU))
    z = moments(r, fill(0.25,3), fill(2.,3); inner_reflect=false, I_in=8.)
    for (j,x) in enumerate(r)
        @test isapprox(z.h[j], M(x,1)/M(x,0); atol=64eps())
    end
    for j in 1:3
        x = (r[j] + r[j+1])/2
        @test isapprox(z.f[j], M(x,2)/M(x,0); atol=64eps())
    end
    # At a spherical inner wall only the core rays return here. The
    # radial chord to R=2 from r=1 has length sqrt(3+mu²)-mu.
    z = moments(r .+ 1, fill(0.25,3), fill(2.,3); spherical=true, inner_reflect=false, I_in=8.)
    mu = [sqrt(1-(j/4)^2) for j in 0:4]
    back = [2 + 6exp(-0.5*(sqrt(3+m^2)-m)) for m in mu]
    # Integrate each linearly reconstructed interval by Simpson's
    # rule, exact here because μ times intensity is quadratic.
    function integral(power)
        sum(1:length(mu)-1) do j
            a,b = mu[j],mu[j+1]
            u,v = back[j],back[j+1]
            (a-b)/6 * (a^power*u + 4*((a+b)/2)^power*(u+v)/2 + b^power*v)
        end
    end
    @test isapprox(z.g_in, integral(1)/integral(0); atol=64eps())
    # Check against the continuous reflected field too. Halving bins
    # must improve its hemispheric mean without retuning the discrete test.
    exact(m) = 2 + 6exp(-0.5*(sqrt(3+m^2)-m))
    nodes = ((1:65536) .- 0.5)./65536
    ref = sum(m->m*exact(m),nodes)/sum(exact,nodes)
    errors = [abs(moments(r .+ 1, fill(0.25,3), fill(2.,3); spherical=true,
                          inner_reflect=false, I_in=8., ncor=n).g_in-ref) for n in (4,8,16,32)]
    @test all(diff(errors) .< 0)
    @test abs(last(z.h)) <= 64eps()
end

@testset "Nonuniform mirror derivatives" begin
    for spherical in (false, true)
        function response(x; bath=0., mirror=true)
            T = typeof(x)
            z = moments(T[0.,0.3,0.5,1.], T[0.3,x,0.7], T[3.,1.,2+x];
                        spherical, outer_reflect=mirror, I_out=T(bath))
            vcat(z.f,z.h,z.g_out)
        end
        @test response(0.4) == response(0.4; bath=10.)
        @test response(0.4; mirror=false) != response(0.4; bath=10., mirror=false)
        # Central differences have a truncation error of order h² and
        # a roundoff term of order eps/h. Use two nearby step sizes.
        ad = ForwardDiff.derivative(response, 0.4)
        for h in (cbrt(eps()), 2cbrt(eps()))
            fd = (response(0.4+h) - response(0.4-h))/(2h)
            @test maximum(abs, fd-ad) < 128*(h^2 + eps()/h)
        end
    end
end

function slab(mode, bath)
    dt = 1e-4
    cfg = TitanConfig(
        mesh=MeshConfig(geometry=:planar,mode=:eulerian,regular_centre=false),
        hydro=HydroConfig(gravity=:none),
        radiation=RadiationConfig(enabled=true,ngroups=1,edges_ev=Float64[]),
        microphysics=MicrophysicsConfig(eos=:ideal,mu_ideal=1.0,opacity=:constant,
            kappa_const=0.4,kinetics=:none,include_deuterium=false,
            include_nucnet=false,include_neutrinos=false),
        convection=ConvectionConfig(enabled=false),
        solver=SolverConfig(integrator=mode,dt_init=dt,dt_min=dt,dt_max=dt))
    L = EqLayout(cfg)
    st = SimState(3,cfg)
    st.r .= (0., 1e8, 2e8, 3e8)
    st.rho .= 1e-8
    st.T .= 1e4
    st.m .= (0., 1., 2., 3.)
    st.dt_next = dt
    eq = Titan.Constants.A_RAD * st.T[1]^4
    st.E .= eq
    bc = BoundarySpec(inner_kind=:wall, outer_kind=:wall, rad_inner=:reflect,
                      rad_outer=:reflect, T_rad_outer=bath)
    out = copy(st)
    res = Titan.Trbdf2.advance_step!(out,NKWorkspace(L.neqn,st.nz+1),cfg,bc,L)
    @test res.ok && res.dt_used == dt && res.mode == mode
    @test out.F[1] == 0 && out.F[end] == 0
    @test out.E == st.E && out.T == st.T
    # Normalize any interior cancellation error by the free streaming flux.
    @test maximum(abs, out.F) <= 64eps()*Titan.Constants.C_LIGHT*eq
    out
end

@testset "Shielding by a reflecting boundary" begin
    for mode in (:trbdf2, :be)
        cold = slab(mode,54.5)
        hot = slab(mode,1e4)
        @test cold.E == hot.E
        @test cold.F == hot.F
        @test cold.T == hot.T
    end
end
end
