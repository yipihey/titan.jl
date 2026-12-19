module GravityOperatorTests
using Test, Titan, ForwardDiff
using Titan.Constants: G_NEWTON
using Titan.MeshMotion: zone_volume
using Titan.Gravity: potential_jump, outer_specific_energy, halo_potential, halo_mass, add_gravity_work!
using Titan.Gravity: binding_quadratic
using Titan.Trbdf2: B_BDF

# Differentiate the entire discrete potential independently of the local stencil.
function binding(dm,r,h)
    m = [zero(eltype(dm)); cumsum(dm)]
    M = ([zero(eltype(dm)); dm] .+ [dm; zero(eltype(dm))])./2
    self = -G_NEWTON*sum(m[j]*M[j]/r[j] for j in 2:length(r))
    return h === nothing ? self : self + sum(M .* halo_potential.(Ref(h),r))
end

@testset "Eulerian potential derivatives" begin
    cloud = Titan.ABN02.production(:eulerian;nz=12)
    for h in (nothing,cloud.bc.ext_halo)
        n = 12
        r = 1e11 .* range(0,1,length=n+1).^1.3
        dm = [zone_volume(r[k],r[k+1],true)/(1+k/n) for k in 1:n]
        m = [0.0;cumsum(dm)]
        grad = ForwardDiff.gradient(x->binding(x,r,h),dm)
        # Compare the shell operator with the derivative of the entire
        # discrete binding energy. Include changes of the exterior mass.
        g = dm .* [1+0.08*sin(k) for k in 1:n]
        b = dm .* [1-0.05*cos(k) for k in 1:n]
        function quadratic(x,y)
            mx,my = [0.;cumsum(x)],[0.;cumsum(y)]
            sum(binding_quadratic(k,r,mx,my,x[k]-y[k]) for k in 1:n)
        end
        bind(x) = binding(x,r,h)
        slope(x,dx) = sum(ForwardDiff.gradient(bind,x).*dx)
        # Allow one rounding of each nodal term per evaluation of
        # binding energy and of both gradients, including the halo.
        bound = 8*(n+1)*eps(maximum(abs,bind.((dm,g,b))))
        for θ in (0.,0.5,0.8,1.)
            linear = slope(dm .+ θ.*(b.-dm),b.-dm)
            @test abs(bind(b)-bind(dm)-linear-(1-2θ)*quadratic(b,dm)) <= bound
        end
        B = B_BDF
        star = g .+ B.*(g.-dm)
        expected = bind(b)-((1+B)*bind(g)-B*bind(dm))
        correction = B*(1+B)*quadratic(g,dm)-quadratic(b,star)
        @test abs(expected-slope(b,b.-star)-correction) <= bound
        @test abs(correction) > bound
        exact = diff(grad)
        jumps = [potential_jump(r,m,j,(dm[j-1]+dm[j])/2,h) for j in 2:n]
        @test jumps ≈ exact rtol=1e-12
        q = outer_specific_energy(r[n],r[end],m[n],m[end],dm[n],h)
        @test q ≈ grad[end] rtol=1e-12
        # Check the actual ledger against the boundary derivative for both
        # inflow and a reversal, keeping every other term identical.
        ideal = MicrophysicsConfig(eos=:ideal,kinetics=:none,include_deuterium=false,
            include_nucnet=false,include_neutrinos=false)
        config(flag) = TitanConfig(hydro=HydroConfig(compatible_gravity_work=flag),
            microphysics=ideal,convection=ConvectionConfig(enabled=false),
            radiation=RadiationConfig(enabled=false))
        s = SimState(n,config(true))
        s.m .= m
        s.r .= r
        s.T .= 1e6
        s.rho .= dm ./ [zone_volume(r[k],r[k+1],true) for k in 1:n]
        bc = BoundarySpec(outer_kind=:inflow,ext_halo=h,rho_outer=1.0,T_outer=1e6)
        L = EqLayout(cloud.cfg)
        for direction in (-1,1)
            u = direction .* range(0,2e5,length=n+1)
            s.u .= u
            ledger(flag) = check_step_energy(s,s,config(flag),bc,2.0,0.5).flux_work
            rho_up = direction < 0 ? bc.rho_outer : s.rho[end]
            @test ledger(true)-ledger(false) ≈ 2*4π*r[end]^2*u[end]*rho_up*grad[end] rtol=1e-11
            flux = 4π .* r.^2 .* u
            R = zeros(L.neqn*(n+1))
            add_gravity_work!(R,L,r,m,u,dm,flux,h)
            work = sum(-G_NEWTON*(m[j]+(h===nothing ? 0.0 : halo_mass(h,r[j]))) *
                       (dm[j-1]+dm[j])/2*u[j]/r[j]^2 for j in 2:n)
            # Includes the outer advected energy in the ledger.
            @test sum(R) ≈ work - sum(grad .* diff(flux)) + flux[end]*q rtol=1e-11
            R[L.it:L.neqn:n*L.neqn] .= 0
            @test all(iszero,R)
        end
    end
end
end
