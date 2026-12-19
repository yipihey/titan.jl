# Run in a fresh Julia process with the same H2 data as the managed run.
module H2SpectrumChecks
using Test, Titan
using ForwardDiff: derivative
using Titan.Config: config_to_dict, config_from_dict, config_from_toml, config_to_toml
using Titan.FreeEnergyEOS: lnZ_H2, _h2_ep, eos_parameters
using Titan.PrimordialNet: equilibrium_constants
using Titan.Constants: K_BOLTZ
include("../scripts/h2_inputs.jl")

function check(root)
    native = TitanConfig()
    @test !occursin("h2_spectrum",config_to_toml(native))
    d = config_to_dict(native)
    m = d["microphysics"]
    m["h2_spectrum"]="racppk"
    @test_throws ErrorException config_from_dict(d)
    m["include_h2_ali"]=true
    m["h2_tables_sha256"]=repeat("a",64)
    m["h2_spectrum"]="other"
    @test_throws ErrorException config_from_dict(d)
    m["h2_spectrum"]="racppk"
    par = eos_parameters(config_from_dict(d).microphysics)
    @test_throws ErrorException lnZ_H2(2600.,0.;par)
    before = lnZ_H2(2600.,0.)
    tables = H2Inputs.load(root)
    @test length(tables.model.levels)==63
    @test H2Inputs.load(root).source_sha256==tables.source_sha256
    @test lnZ_H2(2600.,0.)==before
    @test lnZ_H2(2600.,0.;par)<before

    # Alternate requests at identical density and T to exercise the
    # equilibrium memo and both dual and ordinary evaluation paths.
    function pair(T,p)
        eq = equilibrium_constants(T,1.e16,2.e15,1.e6,1.e15,0.,0.,1.e6;par=p)
        eq.lnK_H2
    end
    regular = eos_parameters(native.microphysics)
    for t in (1800.,2600.,4000.)
        gap(x) = lnZ_H2(x,0.;par=regular)-lnZ_H2(x,0.;par)
        delta(x) = pair(x,par)-pair(x,regular)
        @test isapprox(delta(t),gap(t);atol=8eps(pair(t,par)))
        @test isapprox(derivative(delta,t),derivative(gap,t);atol=8eps(derivative(x->pair(x,par),t)))
        for p in (regular,par)
            ep = first(_h2_ep(t,0.;par=p))
            @test ep ≈ K_BOLTZ*t^2*derivative(x->lnZ_H2(x,0.;par=p),t)
        end
    end
    # Independent tabulated Cp at 2600 K. The full spectrum must improve
    # the agreement with JANAF over the legacy Dunham expansion.
    cp(p) = (2.5+derivative(t->first(_h2_ep(t,0.;par=p)),2600.)/K_BOLTZ)*8.31446261815324
    @test abs(cp(par)-36.111)<abs(cp(regular)-36.111)

    a = Titan.ABN02.production(:z19;nz=12,h2_tables=tables)
    b = Titan.ABN02.production(:z19;nz=12,h2_tables=tables,h2_spectrum=:racppk)
    @test a.cfg!=b.cfg
    @test b.cfg.microphysics.h2_spectrum===:racppk
    @test_throws ArgumentError Titan.Residuals.eval_eos(1.e-8,2600.,b.cfg)
    @test config_from_toml(config_to_toml(b.cfg))==b.cfg
    @test config_from_toml(config_to_toml(a.cfg))==a.cfg
    @test a.st.nh2lev==b.st.nh2lev==63
    mktempdir() do dir
        f=joinpath(dir,"state.h5")
        Titan.save_checkpoint(f,b.st,b.cfg)
        @test isequal(Titan.load_checkpoint(f),(b.st,b.cfg))
    end
end

@testset "H₂ bound states, derivatives and checkpoint identity" begin
    check(only(ARGS))
end
end
