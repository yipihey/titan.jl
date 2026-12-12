module ScienceSmoke
using Titan, Test
using Titan.StellarDiagnostics: surfaces
using Titan.Constants: R_SUN, M_SUN, titan_pfor, titan_slot
using Titan.NewtonKrylov: _at_floor
include(joinpath(@__DIR__,"..","scripts","experiment.jl"))

include("inflow_ledger.jl")

@testset "Science workflow" begin
    test_inflow(Titan.EnergyLedger)
    @test Titan.State.NNUC_COUPLED == Titan.NucNet.NS
    @test Titan.PrimordialNet.D_OVER_H == Titan.Composition.D_OVER_H
    @test_throws ArgumentError Titan.ABN02.production(:eulerian;nz=1)
    @test_throws ErrorException Titan.ABN02.production(:abn02;rtol=0.0)
    for name in (:abn02,:eulerian)
        p = Titan.ABN02.production(name;nz=8)
        st,cfg,bc = p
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
