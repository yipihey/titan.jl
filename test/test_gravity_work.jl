module GravityWorkTests
using Titan, Test
using Titan.Constants, Titan.MeshMotion, Titan.Residuals, Titan.EnergyLedger
include("noh.jl")
include("test_gravity_operator.jl")

function ideal_config(enabled; split=false)
    return TitanConfig(
        hydro=HydroConfig(compatible_gravity_work=enabled,split_gravity_work=split,cq2=0.0),
        radiation=RadiationConfig(enabled=false),
        microphysics=MicrophysicsConfig(eos=:ideal,mu_ideal=1.0,kinetics=:none,
            include_deuterium=false,include_nucnet=false,include_neutrinos=false),
        convection=ConvectionConfig(enabled=false),
        solver=SolverConfig(newton_tol=1e-11,use_krylov=false))
end

function model(enabled; split=false)
    cfg = ideal_config(enabled; split)
    n = 24
    s = SimState(n,cfg)
    s.r .= 1e10 .* range(0,1,length=n+1).^1.2
    s.rho .= [1/(1+5*(k/n)^2) for k in 1:n]
    dm = [s.rho[k]*zone_volume(s.r[k],s.r[k+1],true) for k in 1:n]
    s.m[1] = 0
    s.m[2:end] .= cumsum(dm)
    # Construct exact discrete hydrostatic pressure from the outer cell inward.
    P = fill(1e12,n)
    for j in n:-1:2
        P[j-1] = P[j] + G_NEWTON*s.m[j]*(dm[j-1]+dm[j])/(8π*s.r[j]^4)
    end
    s.T .= P ./ s.rho .* (M_H/K_BOLTZ)
    s.u .= 0
    s,cfg
end

function integrate(enabled,velocity; steps=1, split=false)
    s,cfg = model(enabled;split)
    L = EqLayout(cfg)
    nk = NKWorkspace(L.neqn,s.nz+1)
    bc = BoundarySpec()
    s.u[2:end-1] .= velocity .* sinpi.(s.r[2:end-1]./s.r[end])
    before = copy(s)
    for i in 1:steps
        res = newton_solve!(s,build_old_stage(copy(s),cfg),nk,cfg,bc,L,10.0,0.5)
        @test res.converged
    end
    @test isequal(s.r,before.r)
    report = check_step_energy(before,s,cfg,bc,10.0,0.5)
    @info "closed sphere" enabled velocity steps report.rel_imbalance max_u=maximum(abs,s.u)
    s,before,report
end

# Independent continuum check. A sphere with rho = rho_c sin(x)/x,
# x = pi*r/R and P = 2G R² rho²/pi satisfies dP/dr = -rho Gm/r².
# Truncate at 0.8R inside a wall to avoid introducing a vacuum boundary.
function polytrope(n,enabled;split=false)
    cfg = ideal_config(enabled; split)
    s = SimState(n,cfg)
    radius = 1e10
    rho_c = 1.0
    s.r .= range(0,0.8radius,length=n+1)
    s.u .= 0
    x = π .* s.r ./ radius
    s.m .= (4π*rho_c*(radius/π)^3) .* (sin.(x) .- x.*cos.(x))
    dm = diff(s.m)
    for k in 1:n
        s.rho[k] = dm[k]/zone_volume(s.r[k],s.r[k+1],true)
        s.T[k] = 2G_NEWTON*radius^2/π*s.rho[k]*M_H/K_BOLTZ
    end
    L = EqLayout(cfg)
    nk = NKWorkspace(L.neqn,n+1)
    bc = BoundarySpec()
    for i in 1:10
        res = newton_solve!(s,build_old_stage(copy(s),cfg),nk,cfg,bc,L,10.0,0.5)
        @test res.converged
    end
    rms = sqrt(sum(dm .* (s.u[1:n].^2 .+ s.u[2:end].^2))/2sum(dm))
    @info "polytrope after 100 s" enabled n rms
    rms
end

@testset "Eulerian gravity work" begin
    @testset "Continuum pressure balance" begin
        for (enabled,split) in ((false,false),(true,false),(true,true))
            drift = [polytrope(n,enabled; split) for n in (24,48,96)]
            @test all(drift[2:end] .< drift[1:end-1]./3)
        end
    end
    @test !HydroConfig().compatible_gravity_work
    @test_throws ErrorException Titan.Config.validate_config(TitanConfig(
        mesh=MeshConfig(mode=:lagrangian),hydro=HydroConfig(compatible_gravity_work=true)))
    @testset "Explorer momentum balance at zone outer faces" begin
        s,cfg = model(true)
        frame = Titan.ExplorerFrame.explorer_frame(s,cfg;bc=BoundarySpec())
        f = Dict(k=>v for (k,_,v) in frame.fields)
        gravity = -G_NEWTON .* s.m[2:end-1] ./ s.r[2:end-1].^2
        @test f["mom_gravity"][1:end-1] ≈ gravity
        @test f["mom_pressure"][1:end-1] ≈ -gravity
        @test all(iszero,f["mom_radiation"][1:end-1])
        @test all(iszero,f["mom_advection"][1:end-1])
        @test all(iszero,f["mom_viscosity"][1:end-1])
        # Compare at each face. Cancellation amplifies roundoff in both
        # adjacent pressures by A/M. P -> T -> P takes six operations per
        # side, plus the pressure recurrence. Bound the remaining geometry
        # and force products separately on the gravity scale.
        dm = [s.rho[k]*zone_volume(s.r[k],s.r[k+1],true) for k in 1:s.nz]
        P = s.rho .* (K_BOLTZ/M_H) .* s.T
        for k in eachindex(gravity)
            area_mass = 8π*s.r[k+1]^2 / (dm[k]+dm[k+1])
            pressure_error = 7eps(Float64)*(P[k]+P[k+1])*area_mass
            force_error = 12eps(Float64)*abs(gravity[k])
            @test abs(f["mom_net"][k]) <= pressure_error + force_error
            @test abs(f["mom_net"][k] - (gravity[k]+f["mom_pressure"][k])) <= force_error
        end
        @test all(isnan(v[end]) for (k,v) in f if startswith(k,"mom_"))
    end
    @testset "Force and heat partition" begin
        @test !HydroConfig().split_gravity_work
        @test !haskey(Titan.Config.config_to_dict(ideal_config(true))["hydro"],"split_gravity_work")
        cfg = ideal_config(true;split=true)
        @test Titan.Config.config_from_dict(Titan.Config.config_to_dict(cfg)) == cfg
        @test_throws ArgumentError Titan.Config.validate_config(ideal_config(false;split=true))
        for u in (-1e8,-1.,0.,1.,1e8), gap in (-5.,0.,5.)
            force, heat = Titan.Gravity.split_work(gap,u,4.)
            @test u*force + heat ≈ gap
            @test force*4 ≈ heat*u
        end
    end
    @testset "Split force in the explorer" begin
        s,cfg = model(true; split=true)
        s.u .= -1e5 .* sinpi.(s.r./last(s.r))
        frame = Titan.ExplorerFrame.explorer_frame(s,cfg;bc=BoundarySpec())
        f = Dict(k=>v[1:end-1] for (k,_,v) in frame.fields if startswith(k,"mom_"))
        @test f["mom_gravity"] != -G_NEWTON .* s.m[2:end-1] ./ s.r[2:end-1].^2
        @test f["mom_net"] ≈ f["mom_gravity"] + f["mom_pressure"] +
                               f["mom_viscosity"] + f["mom_advection"] + f["mom_radiation"]
    end
    @testset "Stationary star split=$split" for split in (false,true)
        s,b,r = integrate(true,0.0;steps=20,split)
        @test maximum(abs,s.u) < 1e-5
        @test maximum(abs,s.T./b.T .- 1) < 1e-11
        @test r.rel_imbalance < 1e-12
    end
    @testset "Compression and expansion" begin
        for v in (-1e5,1e5)
            _,_,original = integrate(false,v)
            s,b,r = integrate(true,v)
            @test r.rel_imbalance < 1e-11
            @test r.rel_imbalance < original.rel_imbalance*1e-3
            @test s.m[end] ≈ b.m[end] rtol=1e-12
        end
    end
    @testset "Time-centred binding work in a closed sphere" begin
        for split in (false,true), velocity in (-1e5,0.,1e5), backward in (false,true)
            s,cfg = model(true;split)
            s.u .= velocity .* sinpi.(s.r./last(s.r))
            a = copy(s)
            L,bc = EqLayout(cfg),BoundarySpec()
            nk = NKWorkspace(L.neqn,s.nz+1)
            dt = 10.
            if backward
                result = newton_solve!(s,build_old_stage(a,cfg),nk,cfg,bc,L,dt,1.)
                @test result.converged
                report = check_step_energy(a,s,cfg,bc,dt,1.)
            else
                stage = copy(a)
                s.dt_next = dt
                result = advance_step!(s,nk,cfg,bc,L;st_g_out=stage)
                @test result.ok && result.mode == :trbdf2 && result.dt_used == dt
                report = check_trbdf2_energy(a,stage,s,cfg,bc,s.dt)
            end
            @info "Binding work" velocity backward report.rel_imbalance
            # Same normalized energy criterion as the midpoint compression test.
            @test report.rel_imbalance < 1e-11
            @test isequal(a.r,s.r)
            @test s.m[end] ≈ a.m[end] rtol=1e-12
        end
    end
    @testset "Coupled gravity Jacobian split=$split" for split in (false,true)
        s,cfg = model(true;split)
        s.u[2:end-1] .= -1e5 .* sinpi.(s.r[2:end-1]./s.r[end])
        old = build_old_stage(s,cfg)
        s.T .*= 1.001
        L = EqLayout(cfg)
        c = nkcheck(s,old,cfg,BoundarySpec(),10.0,0.5;
            fixed_dofs=[L.ir,L.iu,s.nz*L.neqn+L.ir,s.nz*L.neqn+L.iu])
        @info "gravity Jacobian" c
        @test c.max_rel_err < 1e-6
        @test c.ad_repeat_err == 0.0
        # A nonzero mass increment exercises both factors of Q in AD.
        s.rho .*= 1.001
        s.m .*= 1.001
        d = nkcheck(s,old,cfg,BoundarySpec(),10.0,1.;
            fixed_dofs=[L.ir,L.iu,s.nz*L.neqn+L.ir,s.nz*L.neqn+L.iu])
        @test d.max_rel_err < 1e-6
        @test d.ad_repeat_err == 0.0
    end
    @testset "Weak gravity spherical shock" begin
        check_noh(HydroConfig(compatible_gravity_work=true))
        check_noh(HydroConfig(compatible_gravity_work=true,split_gravity_work=true))
    end
end
end
