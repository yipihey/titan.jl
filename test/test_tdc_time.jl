using Test, Titan

@testset "TR-BDF2 turbulent drag with a fixed ideal-gas background" begin
    # The only interior face has no stratification, flow or spatial
    # diffusion. The assembled speed row reduces to ℓ w' = -w(w+B),
    # B = 2Ua. Hold the gas fixed to isolate the temporal discretization.
    cfg = TitanConfig(
        mesh=MeshConfig(geometry=:spherical,mode=:eulerian,regular_centre=true),
        hydro=HydroConfig(gravity=:newtonian),
        radiation=RadiationConfig(enabled=false,ngroups=0),
        microphysics=MicrophysicsConfig(eos=:ideal,opacity=:constant,kinetics=:none,
            include_deuterium=false,include_h2_ali=false,include_nucnet=false,include_neutrinos=false),
        convection=ConvectionConfig(enabled=true,alpha_t=0.))
    s = SimState(2,cfg)
    s.r .= (0.,1e10,2e10)
    s.rho .= 1e-5
    s.T .= 1e5
    s.m .= (4π/3*s.rho[1]) .* s.r.^3
    bc,L = BoundarySpec(inner_kind=:wall,outer_kind=:wall),EqLayout(cfg)
    w0 = 3e4
    s.w[2] = w0
    old = build_old_stage(s,cfg)
    sc = Titan.Residuals.compute_scales(s,cfg)
    δ = zeros(3L.neqn)
    R = similar(δ)
    sink = Dict{Symbol,Any}()
    function row(w,history,dt,θ)
        s.w[2] = w
        old.w[2] = history
        residual!(R,δ,s,old,sc,cfg,bc,L,dt,θ;diag_out=sink)
        sink[:F_tdc][2]
    end
    row(w0,w0,1.,1.)
    ℓ = sink[:ell_if][2]
    B = 2*sink[:a_if][2]*sink[:U_if][2]
    @test ℓ > 0 && B > 0 && iszero(sink[:sup_if][2])
    t = ℓ/(w0+B)
    exact = w0*exp(-B*t/ℓ)/(1-w0*expm1(-B*t/ℓ)/B)
    # Evaluate the pre-complementarity equation. The strictly positive
    # root lies inside (0,history), so no active constraint is involved.
    function stage(history,dt,θ)
        lo,hi = 0.,history
        row(lo,history,dt,θ) < 0 < row(hi,history,dt,θ) || error("Unbracketed eddy speed")
        while nextfloat(lo) < hi
            mid = (lo+hi)/2
            if row(mid,history,dt,θ) > 0
                hi = mid
            else
                lo = mid
            end
        end
        lo
    end
    function integrate(n)
        dt = t/n
        w = w0
        for _ in 1:n
            mid = stage(w,Titan.Trbdf2.GAMMA*dt,0.5)
            w = stage(Titan.Trbdf2._cb(mid,w),Titan.Trbdf2.C2*dt,1.)
        end
        abs(w/exact-1)
    end
    errors = integrate.((4,8,16,32))
    orders = log2.(errors[1:end-1] ./ errors[2:end])
    @info "Turbulent relaxation at one initial decay time" ℓ B t exact errors orders
    # Same observed-order band as the radiative relaxation gate.
    @test all(p -> 1.8 <= p <= 2.2, orders)

    # A midpoint step larger than 2ℓ/(B+w0/2) has no positive
    # solution. Demonstrate the transition to the constrained branch
    # and keep the first-order backward Euler limit distinct.
    critical = 2ℓ/(B+w0/2)
    @test row(0.,w0,critical/2,0.5) < 0
    @test row(0.,w0,2critical,0.5) > 0
    @test row(0.,w0,2critical,1.) == -w0
    history = Titan.Trbdf2._cb(0.,w0)
    @test history < 0 && row(0.,history,critical,1.) > 0
end
