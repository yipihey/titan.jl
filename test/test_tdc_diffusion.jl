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

@testset "Finite steps of turbulent diffusion and advection" begin
    t = Titan.TDC
    p = t.TDCPar(α_t=1.,A_s=0.,A_d=0.)
    # Two free speeds (u,v), unit masses and unit conductance.
    # u' = v(v-u), v' = -u(v-u). The solution moves on the unit
    # circle, with tan((angle-π/4)/2) decaying at rate √2.
    g = t.TDCGeom(3,collect(0.:3.),ones(3),ones(3),ones(3),zeros(4),zeros(3))
    b = t.TDCBack(ones(4),zeros(4),zeros(4),ones(4),ones(3),ones(3))
    function solve(old,h,θ)
        v = copy(old)
        r = similar(v)
        # For these small steps the Picard map contracts. Stop at
        # roundoff in the unit speeds, or fail if the map stalls.
        for _ in 1:64
            wθ = θ*v + (1-θ)*old
            t.tdc_F!(r,v,old,g,b,h,p;wθ)
            if maximum(abs,r) <= 4eps()
                Q,_ = t.tdc_exchange(v,old,g,b,h,p;wθ)
                return v,h*Q
            end
            v .-= r
        end
        error("Unconverged diffusion stage")
    end
    initial = [0.,0.6,0.8,0.]
    angle = π/4 + 2atan(tan((atan(0.8,0.6)-π/4)/2)*exp(-sqrt(2.)))
    exact = [0.,cos(angle),sin(angle),0.]
    tr = Titan.Trbdf2
    function evolve(n)
        w = copy(initial)
        first_error = 0.
        energy = zeros(4)
        for _ in 1:n
            mid,q1 = solve(w,tr.GAMMA/n,0.5)
            first_error = max(first_error,maximum(abs,q1))
            history = tr._cb.(mid,w)
            next,q2 = solve(history,tr.C2/n,1.)
            # Difference between square of the combined history and
            # history of squares. The solver folds this into kstar.
            correction = history.^2 - tr._cb.(mid.^2,w.^2)
            energy .+= tr.A_BDF*q1 + q2 + correction
            w = next
        end
        # The midpoint product rule is exact up to the root tolerance
        # and rounding the endpoint squares. Sum the final balance
        # allowance over n steps and two velocity unknowns.
        @test first_error <= 32eps()
        @test abs(sum(energy) - (sum(abs2,w)-1)) <= 32n*eps()
        (;speed=maximum(abs,w-exact),energy=abs(sum(energy)))
    end
    results = evolve.((4,8,16,32))
    for field in (:speed,:energy)
        errors = getproperty.(results,field)
        orders = log2.(errors[1:end-1] ./ errors[2:end])
        @info "Finite turbulent diffusion" field errors orders
        @test all(p -> 1.8 <= p <= 2.2, orders)
    end

    # A unit-duration transfer of 0.5 between the two free nodes.
    # A uniform speed remains unchanged. A gradient moves at the
    # midpoint donor speed, with the new and old masses differenced.
    adv = t.TDCPar(α_t=0.,A_s=0.,A_d=0.)
    for sign in (-1.,1.)
        G = t.TDCGeom(3,g.r,g.Az,fill(2.,3)+sign*[-1.,0.,1.],fill(2.,3),
                      sign*[-0.5,0.5,0.5,-0.5],zeros(3))
        dmθ = (G.mzn+G.mzo)/2
        for (old,w) in (([0.,1.,1.,0.],[0.,1.,1.,0.]),([0.,1.,2.,0.],[0.,2.,4.,0.]))
            wθ = (old+w)/2
            donor = sign > 0 ? wθ[2] : wθ[3]
            power = sign*donor^2/2
            F = similar(w)
            t.tdc_F!(F,w,old,G,b,1.,adv;wθ,dmθ)
            _,parts = t.tdc_exchange(w,old,G,b,1.,adv;wθ)
            @test parts.Fe == [0.,power,0.]
            @test F[2] ≈ ((2-sign/2)*w[2]-2old[2]+sign*donor/2)/(2-sign/4)
            @test F[3] ≈ ((2+sign/2)*w[3]-2old[3]-sign*donor/2)/(2+sign/4)
        end
    end
end
