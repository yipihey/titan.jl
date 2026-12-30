module MatchedIR
using Test, ForwardDiff
include("../scripts/background_balance.jl")
import Titan.TimeRays as Rays
using Titan.Trbdf2: advance_step!
using Titan.NewtonKrylov: NKWorkspace

# One opaque core with a known extra outward hemispheric flux.
# In the outer transparent shells the only attenuation is the
# time derivative. There is no source relative to the incident bath.
function pulse(gain; core_depth=4., speed=0.)
    cfg = TitanConfig(radiation=RadiationConfig(transient_ir=true,matched_ir=true))
    r = collect(0.:4.)
    geo = Rays.geometry(r)
    grid = geo.disk
    n = length(r)-1
    h = 10.
    S = typeof(gain)
    χ = [core_depth,0.,0.,0.]
    old = Rays.field(grid,zeros(length(grid.length),4))
    out = Rays.field(grid,zeros(S,length(grid.length),4))
    exits = similar(out.outward)
    Rays.advance!(out,old,grid,χ,zeros(n),h,0.;exits)
    F = zeros(S,1,n+1)
    # Prescribe the transmitted flux at each thin face so its
    # constraint is satisfied for a stationary medium.
    power = π*gain
    for j in 2:n+1
        F[1,j] = power*C_LIGHT/(4π*r[j]^2)
        j<=n && (power *= exp(-grid.length[j]/h))
    end
    w = (;rθ=r,rcθ=r[2:end].-0.5,dθ=ones(n),chi_m=reshape(χ,1,n),
          Eθ=ones(1,n),f_edd=zeros(S,1,n),uθ=fill(speed,n+1),ur=fill(speed,n+1),
          Aθ=4π.*r.^2,dmθ=grid.volume,Fθ=F)
    Rays.factors!(view(w.f_edd,1,:),geo,out,1.)
    link = Titan.Residuals._match_ir!(w,geo,out,exits,1.,h,χ,0.,cfg)
    (;link,out,h,grid,χ)
end

@testset "Hemispheric power through a transparent envelope" begin
    x = 0.25
    (;link,out,h,grid,χ) = pulse(x)
    @test link.valid
    @test link.gains ≈ [1,1+x,1,1]
    @test link.increments[2] ≈ π*x
    @test iszero(out.inward)
    @test out.power_c[2] == 0 # original ray power on the core side
    expected = π*x
    for k in 2:4
        depth = grid.length[k]/h
        @test out.outward[k] ≈ expected/π*(-expm1(-depth)/depth)
        expected *= exp(-depth)
        @test out.power_c[k+1] ≈ expected
    end
    lab = copy(out.power_c)
    lab[2] = π*x
    shift = Rays.split_streaming!(out,grid,χ,h,lab,1.,link.increments)
    @test shift[1] ≈ -π*x/grid.volume[1]/(χ[1]+1/h)
    @test maximum(abs,shift[2:end]) <= eps()
    for k in 1:4
        @test abs(Rays.balance(grid,out,χ,zeros(4),h,k)) <= 16eps()*π*x*h
    end
    @test !pulse(-1.01).link.valid
    @test all(isone,pulse(0.;core_depth=0.).link.gains)
    # The flux iterate may differ from the ray sweep even on a transparent
    # face. Its value and derivative must not jump as the tie saturates.
    for depth in (0.,0.2-1e-4,0.2,0.2+1e-4,2.0-1e-4,2.0,2.0+1e-4)
        correction(gain) = pulse(gain;core_depth=depth).link.increments[2]
        @test correction(x) ≈ π*x
        @test ForwardDiff.derivative(correction,x) ≈ π
    end
    # On a partial tie, follow the entire discrepancy of the actual
    # lab power. Nothing is left to store in the transparent receiver.
    for depth in (0.25,1.,1.75), gain in (-0.25,0.25)
        trial=pulse(gain;core_depth=depth)
        @test trial.link.valid
        @test trial.link.increments[2] ≈ π*gain
        power=copy(trial.out.power_c)
        power[2]=π*gain
        adjustment=Rays.split_streaming!(trial.out,trial.grid,trial.χ,trial.h,power,
                                        1.,trial.link.increments)
        @test maximum(abs,adjustment[2:end]) <= eps()
        @test all(k->abs(Rays.balance(trial.grid,trial.out,trial.χ,zeros(4),trial.h,k)) ≤
                     32eps()*π*abs(gain)*trial.h,1:4)
    end
    # Test propagation of the derivative through a partially tied face
    # and nonzero velocity, including right-hand pressure feedback.
    response(a) = pulse(a;core_depth=1.,speed=1.e6).out.power_c[end]
    dx = cbrt(eps())
    @test ForwardDiff.derivative(response,x) ≈ (response(x+dx)-response(x-dx))/(2dx) rtol=10dx^2
end

# Integrate the two linear transport equations independently at high
# precision. x is optical depth, y is chord length over light distance.
function exact_profile(I,M,Q,x,y)
    I,M,Q,x,y = BigFloat.((I,M,Q,x,y))
    w(t) = iszero(t) ? one(t) : -expm1(-t)/t
    v(t) = iszero(t) ? one(t)/2 : (1-w(t))/t
    B = min(Q,M/v(x))
    A = (M-B*v(x))/w(x)
    a = x+y
    kernel = exp(-x)*w(y)
    ramp = iszero(x) ? v(a) : (w(a)-kernel)/x
    exit = exp(-a)*I + Q*w(a) + y*(A*kernel+B*ramp)
    Float64(exit),Float64((I-exit+Q+y*M)/a)
end

@testset "Transient ray reconstruction" begin
    # Check roundoff against incident, stored and emitted intensity.
    # Include vacuum, both sides of the series split and dark starts.
    for x in (0.,1e-12,prevfloat(0.5),0.5,10.,1e4), y in (1e-9,1.,1e8),
        (I,M,Q) in ((1.,0.,0.),(0.,0.,1.),(0.,1.,0.),(1.,2.,10.)), bath in (0.,0.125)
        target,mean = exact_profile(I,M,Q,x,y)
        ex,_,source,m,tail = Rays.reconstructed_segment(I-bath,M-bath,0.,Q-x*bath,x,y,bath)
        # The factored formulas use fewer than 64 operations on this scale.
        tol = 64eps()*max(I,M,Q)
        @test abs(ex*(I-bath)+source+bath-target)<=tol
        @test abs(m+tail+bath-mean)<=tol
    end
    function response(x)
        grid = Rays.disk([0.,1.,2.])
        old = Rays.isotropic(grid,[0.1,0.3])
        out = Rays.field(grid,zeros(typeof(x),3,4))
        Rays.advance!(out,old,grid,[x,0.2],[2x,0.1],1.,0.;profile_bath=0.1)
        out.power_c[end]
    end
    # Second-order difference with balanced roundoff and truncation.
    h = cbrt(eps())
    for x in (0.1,1.)
        @test ForwardDiff.derivative(response,x) ≈ (response(x+h)-response(x-h))/(2h) rtol=10h^2
    end
end

@testset "Signed departure from a uniform bath with refined impact rings" begin
    r = collect(range(0.,1.,length=9))
    n = length(r)-1
    @test_throws ArgumentError Rays.disk(r,0)
    native = Rays.geometry(r)
    err = Inf
    for p in (1,2,4,8,16)
        geo = Rays.geometry(r,p)
        g = geo.disk
        @test (geo === native) == (p==1)
        @test Rays.geometry(copy(r),p) === geo
        @test length(g.length)==p*n*(n+1)÷2
        # Sum up to n*p terms with a few operations per term.
        tol = 16n*p*eps()
        uniform = Rays.isotropic(g,ones(n))
        @test all(x->abs(x-1)<=tol,Rays.moments!(uniform,g))
        for k in 1:n
            @test abs(3Rays.pressure_integral(g,uniform,geo.weight,k)/g.volume[k]-1)<=tol
        end
        # Radius, extinction and incident bath are unity. Take the
        # stationary limit and integrate 2μ(1-exp(-2μ)) on [0,1].
        for d in (-0.5,-1e-11,0.,1e-11,0.5)
            old = Rays.isotropic(g,zeros(n))
            field = Rays.isotropic(g,zeros(n))
            Rays.advance!(field,old,g,ones(n),fill(d,n),1/eps(),0.;profile_bath=1.)
            @test all(e->sign(e)==sign(d) && 1+e>0,field.energy)
            flux = field.power_c[end]/π
            @test abs(flux+sum(g.volume.*(field.energy.-d))/π)<=tol*abs(d)
            if d==0.5
                e = abs(flux-d*(1+3exp(-2))/2)
                @test e<err
                err = e
            end
        end
    end
    @test Rays.geometry(r).disk.rings==1
end

@testset "Matched IR configuration and continuation" begin
    (;st,cfg,bc,E,radius) = bath_state(8,8.,-1e4,true;source_ratio=1.2,transient_ir=true)
    d = config_to_dict(cfg)
    @test !haskey(d["radiation"],"ir_rings")
    for (count,enabled) in ((0,true),(-1,true),(2,false))
        bad = deepcopy(d)
        bad["radiation"]["ir_rings"] = count
        bad["radiation"]["transient_ir"] = enabled
        @test_throws ArgumentError config_from_dict(bad)
    end
    @test !haskey(d["radiation"],"matched_ir")
    @test !haskey(d["radiation"],"reconstruct_ir")
    invalid = deepcopy(d)
    invalid["radiation"]["transient_ir"] = false
    invalid["radiation"]["reconstruct_ir"] = true
    @test_throws ArgumentError config_from_dict(invalid)
    d["radiation"]["matched_ir"] = true
    matched = config_from_dict(d)
    @test cfg != matched
    d["radiation"]["transient_ir"] = false
    @test_throws ArgumentError config_from_dict(d)
    d["radiation"]["transient_ir"] = true
    d["radiation"]["flux_tie_hi"] = matched.radiation.flux_tie_lo
    @test_throws ArgumentError config_from_dict(d)
    for integrator in (:trbdf2,:be), reconstruct in (false,true), p in (1,2)
        options = config_to_dict(matched)
        options["radiation"]["ir_rings"] = p
        options["radiation"]["reconstruct_ir"] = reconstruct
        options["solver"]["integrator"] = String(integrator)
        c = config_from_dict(options)
        s = copy(st)
        @test all(iszero,s.ir_history)
        s.ir_history = zeros(Titan.State.ir_shape(s.nz,c))
        L = EqLayout(c)
        work() = NKWorkspace(L.neqn,s.nz+1)
        nk = work()
        s.dt_next = radius/C_LIGHT/20
        initial = copy(s.ir_history)
        old = build_old_stage(s,c)
        @test advance_step!(s,nk,c,bc,L).ok
        @test old.ir.old == initial
        grid = Rays.disk(s.r,p)
        angular = Rays.moments!(Rays.field(grid,s.ir_history),grid)
        @test maximum(abs,s.E[1,:] .- E .+ s.ir_lo .- angular) < E*c.solver.newton_tol
        mktempdir() do dir
            file = joinpath(dir,"matched.h5")
            if p>1
                @test_throws ErrorException save_checkpoint(file,st,c)
            end
            save_checkpoint(file,s,c)
            restored,saved = load_checkpoint(file)
            @test saved == c && saved.radiation.matched_ir
            @test saved.radiation.ir_rings == p
            @test saved.radiation.reconstruct_ir == reconstruct
            @test advance_step!(s,nk,c,bc,L).ok
            @test advance_step!(restored,work(),saved,bc,L).ok
            @test isequal(s,restored)
        end
    end
end
end
