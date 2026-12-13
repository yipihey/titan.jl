using Test, Titan, ForwardDiff, LinearAlgebra

@testset "Turbulent diffusion transports w² on the same dual volumes as w" begin
    t = Titan.TDC
    par = t.TDCPar(α_t=1., A_s=0., A_d=0.)
    function geometry(r,ρ,l)
        n = length(ρ)
        c = (r[1:end-1] + r[2:end])/2
        A = 4π .* c.^2
        m = (4π/3) .* ρ .* diff(r.^3)
        G = t.TDCGeom(n,r,A,m,m,zeros(n+1),zeros(n))
        B = t.TDCBack(ones(n+1),zeros(n+1),zeros(n+1),l.(r),ρ,l.(c))
        G,B
    end

    # No time, advection, or local terms. The negative velocity residual
    # is the instantaneous speed derivative, even at a resting face.
    function accel(w,G,B)
        F = similar(w)
        t.tdc_F!(F,w,w,G,B,1.,par)
        -F
    end
    # Three unequal shells. Only the middle one connects free speeds.
    # Its power must enter the two neighbouring dual volumes oppositely.
    G,B = geometry([0.,1.,1.25,3.],[2.,3.,1.],x->1+x)
    m = G.mzn
    M = (m[1:end-1] + m[2:end])/2
    for (a,b) in ((1.,1.),(1.,3.),(3.,1.),(0.,3.),(3.,0.),(0.,0.))
        w = [0.,a,b,0.]
        f = accel(w,G,B)[2:3]
        Q,p = t.tdc_exchange(w,w,G,B,1.,par)
        @test iszero(p.Fd[1]) && iszero(p.Fd[end])
        @test iszero(Q[1]) && iszero(Q[end])
        # Allow for rounding the two masses, products, and quotient.
        rate = 2 .* M .* [a,b] .* f
        @test rate ≈ -Q[2:3] rtol=16eps()
        @test abs(sum(rate)) <= 16eps()*sum(abs,rate)
        @test a == b ? iszero(f) : (b-a)*f[1] >= 0 && (b-a)*f[2] <= 0
        if a == 0 && b > 0
            @test f[1] > 0
        end
        # AD must not evaluate a quotient by w, even when both are zero.
        tangent = ForwardDiff.jacobian(v -> accel([zero(v[1]),v...,zero(v[1])],G,B)[2:3],[a,b])
        @test all(isfinite,tangent)
        # Differentiate the total power identity with respect to both speeds.
        @test norm(M .* f + tangent'*(M .* [a,b]),Inf) <=
              32eps()*(norm(M .* f,Inf) + norm(tangent,1)*norm(M .* [a,b],Inf))
    end

    # An interior face insulated from both boundaries by extra shells.
    # Check the actual power as well as cancellation, which a zero
    # operator would satisfy trivially.
    g,b = geometry([0.,1.,2.,4.,5.,7.],[2.,1.,3.,4.,2.],x->1+x)
    w = [0.,1.,1.,3.,3.,0.]
    f = accel(w,g,b)
    _,p = t.tdc_exchange(w,w,g,b,1.,par)
    # At r=3 use ρ=3, ℓ=4 and harmonic speed 1.5, d(w²)/dr=4.
    power3 = -4π * 3^2 * 3 * 4 * 1.5 * 4
    @test p.Fd[3] ≈ power3 rtol=16eps()
    @test (g.mzn[2]+g.mzn[3])*w[3]*f[3] ≈ -power3 rtol=16eps()
    @test (g.mzn[3]+g.mzn[4])*w[4]*f[4] ≈ power3 rtol=16eps()

    # On a uniform, unit-density planar mesh with constant ℓ and unit
    # spacing, the old divergence plus squared gradients already gives
    # precisely the same velocity equation.
    plane = t.TDCGeom(5,collect(0.:5.),ones(5),ones(5),ones(5),zeros(6),zeros(5))
    uniform = t.TDCBack(ones(6),zeros(6),zeros(6),ones(6),ones(5),ones(5))
    w = [0.,1.,0.,4.,2.,0.]
    jump = diff(w)
    div = diff((w[1:end-1]+w[2:end]) .* jump/2)
    @test accel(w,plane,uniform)[2:end-1] == div + (jump[1:end-1].^2 + jump[2:end].^2)/2

    # Manufactured smooth profile. Compare the interior acceleration to
    # (r² ρ ℓ w² w′)′ / (r² ρ w) on stretched meshes, excluding only
    # the two prescribed boundary values. Test the L1 error by dual mass.
    function spatial_error(n)
        r = [x*(1+x)/2 for x in range(0.,1.,length=n+1)]
        ρ(x) = 1+x^2
        l(x) = 1+x
        v(x) = x^2*(1-x)^2
        power(x) = x^2*ρ(x)*l(x)*v(x)^2*ForwardDiff.derivative(v,x)
        exact(x) = ForwardDiff.derivative(power,x)/(x^2*ρ(x)*v(x))
        g,b = geometry(r,ρ.((r[1:end-1] + r[2:end])/2),l)
        weights = (g.mzn[1:end-1] + g.mzn[2:end])/2
        err = accel(v.(r),g,b)[2:end-1] - exact.(r[2:end-1])
        sum(weights .* abs.(err))
    end
    errors = spatial_error.((32,64,128,256,512))
    orders = log2.(errors[1:end-1] ./ errors[2:end])
    @info "Spherical turbulent diffusion" errors orders
    # Allow 5% below order two for the finite-spacing terms, on two
    # successive refinements so one fortuitous error ratio cannot pass.
    @test all(p -> p > 1.9,orders[end-1:end])
end
