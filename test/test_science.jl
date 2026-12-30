module ScienceSmoke
using Titan, Test
using Titan.StellarDiagnostics: surfaces
using Titan.Constants: R_SUN, M_SUN, titan_pfor, titan_slot
using Titan.NewtonKrylov: _at_floor
include(joinpath(@__DIR__,"..","scripts","refine.jl"))

include("inflow_ledger.jl")
include("test_ledger_precision.jl")
include("test_exchange_precision.jl")
include("fixed_faces.jl")
include("test_grid_band.jl")
include("test_rosseland_tail.jl")
include("test_radiation_budget.jl")
include("test_tdc_mixing.jl")
include("test_buoyancy_pressure.jl")
include("test_parcel_adiabat.jl")
include("test_tdc_diffusion.jl")
include("test_tdc_exchange.jl")
include("test_radiation_work.jl")
include("test_outer_reflection.jl")

include("test_clock.jl")
include("test_compare.jl")
include("test_red_cloud.jl")

@testset "Science workflow" begin
    @testset "Turbulent diffusion" begin
        d = Titan.Config.config_to_dict(Titan.Config.TitanConfig())
        for a in (0.,0.01,1.)
            d["convection"]["alpha_t"] = a
            @test Titan.Config.config_from_dict(d).convection.alpha_t == a
        end
        for a in (-0.01,Inf,NaN)
            d["convection"]["alpha_t"] = a
            @test_throws ErrorException Titan.Config.config_from_dict(d)
        end
    end
    test_inflow(Titan.EnergyLedger)
    @testset "Target spacing after a retry" begin
        t = 1.3577726555507456e14
        target = 1.3578317821007898e14
        proposal = 5.9126550044140625e9
        @test nextfloat(t+proposal) == target
        cap = Experiment.target_cap(t,target,proposal,1e-9)
        @test t < t+cap < target
        @test cap <= proposal && target-(t+cap) <= proposal
        @test t+cap+Experiment.target_cap(t+cap,target,proposal,1e-9) == target
        @test Experiment.target_cap(t,target,2proposal,1e-9,proposal) == cap
        @test Experiment.target_cap(t,target,proposal,1e-9,1.) == 1.
        @test Experiment.target_cap(t,target,target-t,1e-9) == target-t
        @test Experiment.target_cap(t,target,proposal,proposal) == target-t
        @test Experiment.target_cap(t,Inf,proposal,1e-9) == Inf
        @test Experiment.target_cap(t,nextfloat(t),proposal,1e-9) == eps(t)
    end
    @testset "Time refinement" begin
        prob = Experiment.reference("massive",-1.0)
        archived = Experiment.reference("cloud",-1.0)
        @test prob.bc.rho_outer == archived.st.rho[end]
        @test prob.bc.T_outer == archived.st.T[end]
        a = prob.st
        rest = copy(a)
        rest.u .= 0
        @test gravity_power(rest,rest,prob.bc,0.5) == 0
        rest.u[end] = -1.0
        @test gravity_power(rest,rest,prob.bc,1.0) == 0
        rest.u[2] = -1.0
        mass = sum(rest.rho[k]*zone_volume(rest.r[k],rest.r[k+1],true) for k in 1:2)/2
        expected = mass*Titan.Constants.G_NEWTON*rest.m[2]/rest.r[2]^2
        @test gravity_power(rest,rest,(;ext_halo=nothing),1.0) ≈ expected
        b = copy(a)
        @test all(iszero,profile_changes(a,b))
        b.T[1] *= 2
        @test profile_changes(a,b).T_c_rel == 0.5
        b.time += 1
        @test_throws ErrorException profile_changes(a,b)
        b.time = a.time
        b.r[5] *= 1.1
        @test_throws ErrorException profile_changes(a,b)
        mktempdir() do dir
            path = joinpath(dir,"solver.csv")
            header = "step,mode,dt_s,rejected_newton,rejected_error\n"
            write(path,header*"1,trbdf2,100,0,0\n")
            @test isnothing(check_history(path,1,100.0))
            @test_throws ErrorException check_history(path,2,100.0)
            @test_throws ErrorException check_history(path,1,200.0)
            for row in ("1,be_fallback,100,0,0","1,trbdf2,100,1,0","1,trbdf2,100,0,1")
                write(path,header*row*"\n")
                @test_throws ErrorException check_history(path,1,100.0)
            end
            energy = joinpath(dir,"conservation.csv")
            write(energy,"dE_tot,flux_work,src_net\n-3,5,1\n-2,5,2\n")
            @test interval_budget(energy,2).relative_to_largest_term == 0.2
            @test_throws ErrorException interval_budget(energy,3)
            out = joinpath(dir,"changes.csv")
            refinement_table(out,a,a,a)
            @test all(endswith(",missing"), readlines(out)[2:end])
        end
    end
    @test Titan.State.NNUC_COUPLED == Titan.NucNet.NS
    @test Titan.PrimordialNet.D_OVER_H == Titan.Composition.D_OVER_H
    @test_throws ArgumentError Titan.ABN02.production(:eulerian;nz=1)
    @test_throws ErrorException Titan.ABN02.production(:abn02;rtol=0.0)
    @test_throws ArgumentError Titan.ABN02.build_abn02_state(;include_h2_ali=true)
    for name in (:abn02,:eulerian,:z19)
        p = Titan.ABN02.production(name;nz=8)
        st,cfg,bc = p
        @test !cfg.microphysics.include_h2_ali && st.nh2lev == 0
        @test all(>(0), diff(st.r))
        @test all(>(0), diff(st.m))
        @test st.Y_nuc[2,1] == Titan.PrimordialNet.D_OVER_H * st.Y_nuc[1,1]
        @test sum(Titan.NucNet.AA .* st.Y_nuc[:,1]) ≈ 1.0
        @test bc.outer_kind == (name == :abn02 ? :constant_p : :inflow)
        mktempdir() do dir
            save_config(joinpath(dir,"config.toml"),cfg)
            path=joinpath(dir,"boundary.toml")
            Experiment.toml(path,Experiment.boundary_dict(bc))
            before=copy(st)
            file=Experiment.checkpoint(dir,st,cfg)
            checksum=Experiment.digest(joinpath(dir,"ck",file))
            restored=Experiment.restore(dir)
            @test isequal(restored.st,before)
            @test restored.cfg == cfg
            @test Experiment.boundary_dict(restored.bc) == Experiment.boundary_dict(bc)
            child=Experiment.branch(dir,0.005)
            @test child.cfg.solver.dterr_rtol == 0.005
            @test isequal(child.st,st)
            @test Experiment.restore(dir).cfg == cfg
            st.w[1]=1e-20
            @test_throws ErrorException Experiment.checkpoint(dir,st,cfg)
            @test Experiment.digest(joinpath(dir,"ck",file)) == checksum
            open(path,"a") do io
                println(io,"# tampered")
            end
            @test_throws ErrorException Experiment.restore(dir)
        end
    end

    @testset "ABN02 first epoch" begin
        st,cfg,bc = Titan.ABN02.production(:z19;nz=100)
        @testset "Partial pressure support at fixed enclosed mass" begin
            mass = 10.0^1.86024 # observed outward velocity maximum
            for spacing in (:log,:sinh), nz in (100,200)
                s,c,b = Titan.ABN02.production(:z19;nz,spacing,support_msun=mass)
                ref = Titan.ABN02.production(:z19;nz,spacing)
                n = searchsortedfirst(ref.st.m,mass*M_SUN)-1
                @test c == ref.cfg && Experiment.boundary_dict(b)==Experiment.boundary_dict(ref.bc)
                @test s.r==ref.st.r && iszero(s.r[1]) && iszero(s.m[1]) && iszero(s.u[1])
                @test all(diff(s.m).>0) && s.m[n+1:end]==ref.st.m[n+1:end]
                @test s.u[n+1:end]==ref.st.u[n+1:end] && minimum(s.u)<0<maximum(s.u)
                @test s.T[n+1:end]==ref.st.T[n+1:end] && s.rho[n+1:end]==ref.st.rho[n+1:end]
                @test s.x_chem[:,n+1:end]==ref.st.x_chem[:,n+1:end]
                @test s.E==ref.st.E && s.F[:,n+1:end]==ref.st.F[:,n+1:end]
                @test isapprox(sum(s.F[:,2])/s.u[2],sum(ref.st.F[:,2])/ref.st.u[2];rtol=4eps())
                old = Titan.Residuals.build_old_stage(s,c)
                @test sum(old.dm[1:n]) ≈ s.m[n+1] rtol=32eps()
                p = old.p_gas
                need = [Titan.Constants.G_NEWTON*(s.m[i+1]+Titan.Gravity.halo_mass(b.ext_halo,s.r[i+1]))*
                        (old.dm[i]+old.dm[i+1])/(8π*s.r[i+1]^4) for i in 1:n]
                f = (p[1]-p[n+1])/sum(need)
                @test 0 < f < 1
                # Small central drops can be below one pressure spacing.
                # Compare absolute errors on the pressure scale instead.
                @test all(abs.(p[1:n] .- p[2:n+1] .- f.*need) .<= 128 .* eps.(p[1:n]))
            end
            for mass in (0.,-1.,Inf,NaN,1e8)
                @test_throws ArgumentError Titan.ABN02.production(:z19;support_msun=mass)
            end
            @test_throws ArgumentError Titan.ABN02.production(:eulerian;support_msun=1.)
        end
        @testset "Cloud convection control" begin
            p = Titan.ABN02.production(:z19;nz=100,include_convection=false)
            @test isequal(st,p.st)
            @test Experiment.boundary_dict(bc) == Experiment.boundary_dict(p.bc)
            @test cfg.convection.enabled && !p.cfg.convection.enabled
            d = Titan.Config.config_to_dict(cfg)
            d["convection"]["enabled"] = false
            @test Titan.Config.config_to_dict(p.cfg) == d
            @test Experiment.check_layout(p.st,p.cfg).iw == 0
            @test all(iszero,p.st.w)
            for action in ("branch","resume","replay")
                args = [action,"unused","z19","12","-1","default","0.03","0","60","1","1","1e15",
                        "","","false","","1","log","true"]
                @test_throws ErrorException Experiment.main(args)
            end
        end
        @testset "Nested inner logarithmic shells" begin
            for n in (1,35,99)
                f = Titan.ABN02.production(:z19;nz=101+n,core_cells=2,bisect_log=n).st
                shared = [1; [j+1+min(j-2,n) for j in 2:101]]
                @test f.r[shared] == st.r
                @test f.m[shared] == st.m
                @test f.u[shared] == st.u
                @test f.r[2] == st.r[2]/2
                @test f.r[4:2:2n+2] ≈ sqrt.(st.r[2:n+1].*st.r[3:n+2])
                @test f.T[2n+3:end] == st.T[n+2:end]
                @test f.rho[2n+3:end] == st.rho[n+2:end]
            end
            @test_throws ArgumentError Titan.ABN02.production(:abn02;bisect_log=1)
            @test_throws ArgumentError Titan.ABN02.production(:z19;spacing=:sinh,bisect_log=1)
            for n in (-1,50)
                @test_throws ArgumentError Titan.ABN02.production(:z19;nz=100,bisect_log=n)
            end
        end
        @testset "Resolve the central sphere at fixed outer faces" begin
            for n in (2,4,8)
                fine = Titan.ABN02.production(:z19;nz=99+n,core_cells=n)
                f = fine.st
                @test fine.cfg == cfg
                @test Experiment.boundary_dict(fine.bc) == Experiment.boundary_dict(bc)
                @test f.nz == 99+n
                @test f.r[1:n+1] == [st.r[2]*(i/n) for i in 0:n]
                @test all(>(0),diff(f.r))
                for name in (:r,:m,:u,:w)
                    @test getproperty(f,name)[n+1:end] == getproperty(st,name)[2:end]
                end
                @test f.F[:,n+1:end] == st.F[:,2:end]
                for name in (:rho,:T)
                    @test getproperty(f,name)[n+1:end] == getproperty(st,name)[2:end]
                end
                for name in (:E,:x_chem,:Y_nuc)
                    @test getproperty(f,name)[:,n+1:end] == getproperty(st,name)[:,2:end]
                end
                @test all(==(st.rho[1]),f.rho[1:n])
                # Enclosed mass varies as r³, and velocity as r inside
                # the unresolved uniform centre of the initial profile.
                @test f.m[2:n+1] ≈ st.m[2].*((1:n)./n).^3 rtol=8eps()
                @test f.u[2:n+1] ≈ st.u[2].*((1:n)./n) rtol=8eps()
            end
            for n in (0,100)
                @test_throws ArgumentError Titan.ABN02.production(:z19;nz=100,core_cells=n)
            end
            @test_throws ArgumentError Titan.ABN02.production(:abn02;core_cells=2)
        end
        red = Titan.ABN02.production(:eulerian;nz=100)
        @test cfg == red.cfg
        @test st.r == red.st.r
        @test bc.ext_halo.r_tab == red.bc.ext_halo.r_tab
        @test bc.ext_halo.rho_tab == red.bc.ext_halo.rho_tab
        @test 0 < st.rho[1] < red.st.rho[1]
        # Independent Figure 2 blue-curve anchors at the inner and outer boundaries.
        radius = 10.0^(-0.69968) * Titan.Constants.PC_CM
        mass = 10.0^0.24324 * M_SUN
        @test st.rho[1] ≈ mass/(4π*radius^3/3)
        # Independent slopes and temperature samples bracketing 22.55 pc.
        slope = (3.76775-3.67024)/(1.36697-1.27742)
        logmass = 3.67024+slope*(log10(22.55)-1.27742)
        @test bc.rho_outer ≈ slope*10^logmass*M_SUN/(4π*st.r[end]^3) rtol=32eps()
        @test log10(bc.T_outer) ≈ 2.93670+(logmass-3.67134)*(2.96832-2.93670)/(3.76232-3.67134)
        tiny = Titan.ABN02.build_abn02_state(;epoch=:z19,inner_radius=R_SUN,R_out_pc=0.1)
        @test tiny.bc.rho_outer == tiny.st.rho[1]
        @testset "Smooth radial spacing from the origin" begin
            faces = Titan.ABN02._sinh_faces!
            @test faces(zeros(5),2.,8.) == [0.,2.,4.,6.,8.]
            @test_throws ArgumentError faces(zeros(5),2.1,8.)
            @test_throws ArgumentError faces(zeros(5),0.,8.)
            @test_throws ArgumentError Titan.ABN02.production(:z19;spacing=:sinh,core_cells=2)
            @test_throws ArgumentError Titan.ABN02.production(:abn02;spacing=:sinh)
            @test_throws ArgumentError Titan.ABN02.production(:z19;spacing=:unknown)
            for n in (100,200,400)
                f = Titan.ABN02.production(:z19;nz=n,spacing=:sinh)
                a = f.st
                @test f.cfg == cfg
                @test Experiment.boundary_dict(f.bc) == Experiment.boundary_dict(bc)
                @test a.r[1] == a.m[1] == a.u[1] == 0
                @test a.r[2] == 0.03*R_SUN
                @test a.r[end] == st.r[end]
                @test a.m[end] == st.m[end]
                @test all(>(0),diff(a.m))
                widths = diff(a.r)
                @test all(>(0),diff(widths))
                ratios = widths[2:end]./widths[1:end-1]
                # A single sinh profile has a constant three-point recurrence.
                # The outer endpoint is set explicitly, so allow accumulated
                # argument rounding (order n eps) at that final point.
                c = a.r[3]/a.r[2]
                @test all(i -> isapprox(a.r[i+1]+a.r[i-1],c*a.r[i];rtol=n*eps()),2:n)
                @test first(ratios) < last(ratios)
                @test a.u[2]/a.r[2] ≈ a.u[3]/a.r[3]
                @test a.rho[1] == st.rho[1]
                @test all(1:n) do k
                    dm = a.rho[k]*zone_volume(a.r[k],a.r[k+1],true)
                    abs(a.m[k+1]-a.m[k]-dm) <= 16eps()*a.m[k+1]
                end
            end
        end
        knot = Titan.ABN02.build_abn02_state(;epoch=:z19,inner_radius=R_SUN,R_out_pc=10.0^1.36697)
        @test knot.bc.rho_outer ≈ slope*knot.st.m[end]/(4π*knot.st.r[end]^3) rtol=8eps()
        for n in (100,200,400)
            p = Titan.ABN02.production(:z19;nz=n)
            cloud = p.st
            @test Experiment.boundary_dict(p.bc) == Experiment.boundary_dict(bc)
            @test Experiment.boundary_dict(Titan.ABN02.production(:eulerian;nz=n).bc) ==
                  Experiment.boundary_dict(red.bc)
            kmax = searchsortedlast(cloud.r,radius)-1
            @test 1 < kmax < n
            @test all(==(cloud.rho[1]),view(cloud.rho,1:kmax))
            @test cloud.rho[kmax+1] != cloud.rho[1]
            # The mass and the factored volume are evaluated by different
            # products. Use enclosed mass to scale subtraction roundoff.
            @test all(1:n) do k
                dm = cloud.rho[k]*zone_volume(cloud.r[k],cloud.r[k+1],true)
                abs(cloud.m[k+1]-cloud.m[k]-dm) <= 16eps()*cloud.m[k+1]
            end
        end
        @test st.T[1] ≈ 10.0^2.24260
        @test st.x_chem[Titan.PrimordialNet.I_H2,1]*cfg.microphysics.x_primordial ≈ 10.0^(-3.12589)
        @test all(==(1e-4),st.x_chem[Titan.PrimordialNet.I_HP,:])
        f = (log10(22.55)-1.27742)/(1.36697-1.27742)
        @test log10(st.m[end]/M_SUN) ≈ (1-f)*3.67024+f*3.76775
        @test st.u[1] == 0 && maximum(st.u)>0 && st.u[end]<0
        @test st.u[2]/st.r[2] ≈ st.u[3]/st.r[3]
        @test_throws ArgumentError Titan.ABN02.build_abn02_state(epoch=:unknown)
        @test_throws ArgumentError Titan.ABN02.build_abn02_state(epoch=:z19,R_out_pc=300.0)
    end

    for label in keys(Experiment.TOML.parsefile(joinpath(Experiment.LIBRARY,"library.toml")))
        ref=Experiment.reference(label,-1.0)
        @test ref.st.nz==100
        @test ref.cfg.mesh.mode==:eulerian
    end

    # Analytic ideal-gas sound speed with three distinct faces.
    cfg = TitanConfig(microphysics=MicrophysicsConfig(eos=:ideal,kinetics=:none,
        include_deuterium=false,include_h2_ali=false,include_nucnet=false,include_neutrinos=false))
    st = SimState(6,cfg)
    st.r .= (0:6).*R_SUN
    st.m .= (0:6).*M_SUN
    st.T .= 1e4
    st.rho .= 1.0
    c = Titan.StellarDiagnostics.sound_speed(st,cfg,1)
    st.u[3]=-0.15*c
    st.u[4]=-0.5*c
    st.u[5]=-2*c
    d=surfaces(st,cfg)
    @test d.R_hydrostatic ≈ 1
    @test d.R_surface ≈ 3
    @test d.R_accretion_shock ≈ 4
    @test d.M_enclosed_shock ≈ 4
    @test d.has_protostar
    st.u .= 0
    @test isnan(surfaces(st,cfg).R_accretion_shock)

    @test _at_floor(1e-250,1.01e-250,0.0,1.0,nothing,0.,0.,0.,true,false)
    @test !_at_floor(1e-250,1.01e-250,0.0,1.0,nothing,0.,0.,0.,false,false)
    @test _at_floor(1.,1e-250,-60.,1e-15,1.,0.1,1.,1e-9,false,false)

    if Threads.nthreads()>1
        held=Set{Int}()
        gate=ReentrantLock()
        collisions=Threads.Atomic{Int}(0)
        @sync for _ in 1:4
            Threads.@spawn titan_pfor(12) do _
                s=titan_slot()
                s==0 && return
                lock(gate) do
                    s in held && Threads.atomic_add!(collisions,1)
                    push!(held,s)
                end
                yield()
                lock(gate) do
                    delete!(held,s)
                end
            end
        end
        @test collisions[]==0
        @test all(c->!c[],Titan.Constants._leased)
    end
end
end

module ProfileInputs
using Test
include(joinpath(@__DIR__,"..","scripts","profile_cost.jl"))

@testset "Profile only identified states" begin
    p = profile_input("cloud")
    @test profile_input(nothing).cfg.mesh.mode == :lagrangian
    @test profile_input(joinpath(Experiment.LIBRARY,"cloud.h5")).cfg.mesh.mode == :eulerian
    mktempdir() do dir
        Experiment.initialize(dir,p)
        p.st.T[1] += 1
        name = Experiment.checkpoint(dir,p.st,p.cfg)
        for source in (dir,joinpath(dir,"ck",name))
            saved = profile_input(source)
            @test isequal(saved.st,p.st)
            @test saved.cfg == p.cfg
            @test Experiment.boundary_dict(saved.bc) == Experiment.boundary_dict(p.bc)
        end
        detached = joinpath(dir,"detached.h5")
        write(detached,"unrecognized")
        @test_throws ErrorException profile_input(detached)
    end
end
end
