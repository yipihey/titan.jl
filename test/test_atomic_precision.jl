module TestAtomicPrecision
using Test, ForwardDiff
using Titan
using Titan.Config: TitanConfig, MicrophysicsConfig, RadiationConfig, SolverConfig,
                    config_to_dict, config_from_dict, validate_config
using Titan.ModelAtom: _single_power, _double_power, solve_cr_triplet_summary
using Titan.Residuals: _atomic_remainder

@testset "Atomic emission and absorption near detailed balance" begin
    # n_u=1 and n_l=3 or 4 balance the forward and reverse rates
    # at occupation 1/2. Include both adjacent binary64 inputs.
    for e in (0.,prevfloat(0.5),0.5,nextfloat(0.5),1.)
        oneph = Float64(_single_power(e,1.,1.,1.,1.,3.,1.,1.,1.))
        twoph = Float64(_double_power(e,1.,1.,1.,4.,1.,1.,1.))
        x = BigFloat(e)
        @test oneph==Float64(1+x-3*x)
        @test twoph==Float64(1-4*x*x)
    end
    # Carry the low words and the rounding of the high-word average.
    for θ in (0.5,1.), E in (0.,1.e-40,9.,7600.,1.e20)
        prior = nextfloat(E)
        lo,old = eps(E)/4,-eps(prior)/8
        mean = θ*E+(1-θ)*prior
        tail = _atomic_remainder(E,lo,prior,old,mean,θ)
        exact = θ*(BigFloat(E)+lo)+(1-θ)*(BigFloat(prior)+old)
        @test tail==Float64(exact-mean)
    end
end

@testset "Atomic populations, rates and derivatives" begin
    edges = collect(Float64,Titan.Constants.DEFAULT_MG6_EDGES_EV)
    function atom(E,wide)
        solve_cr_triplet_summary(1.e4,1.e6,1.e9,1.e6,1.e8,1.e5,1.e3,E,6,edges;
                                 track_line_slope=true,compensated_lines=wide)
    end
    @test_throws DimensionMismatch atom(ones(2),true)
    E = [9.,7.6e3,1.,1.,1.,1.]
    a,b = atom(E,false),atom(E,true)
    @test a.line_slope==b.line_slope
    for name in (:H,:He1,:He2)
        left,right = getproperty(a,name),getproperty(b,name)
        @test left.E_exc==right.E_exc
        @test left.net_ion==right.net_ion
        @test all(left.Λ_bb_g[g]==right.Λ_bb_g[g] for g in 3:6)
    end
    reference = copy(b.buf)
    for seed in (0.,1.)
        d = [ForwardDiff.Dual(x,seed) for x in E]
        raw = copy(atom(d,false).buf)
        wide = atom(d,true)
        @test ForwardDiff.value.(wide.buf)==reference
        @test ForwardDiff.partials.(wide.buf)==ForwardDiff.partials.(raw)
    end
end

@testset "Explicit MG6 arithmetic and checkpoint compatibility" begin
    cfg = TitanConfig(solver=SolverConfig(correct_thermal_groups=true,compensated_atomic_lines=true),
                      radiation=RadiationConfig(compensated_exchange=true,transient_ir=true),
                      microphysics=MicrophysicsConfig(include_h2_ali=true,h2_tables_sha256=repeat("0",64)))
    @test !haskey(config_to_dict(TitanConfig())["solver"],"compensated_atomic_lines")
    @test validate_config(config_from_dict(config_to_dict(cfg)))==cfg
    for (section,key) in (("solver","correct_thermal_groups"),("radiation","compensated_exchange"))
        d = config_to_dict(cfg)
        d[section][key] = false
        @test_throws ArgumentError validate_config(config_from_dict(d))
    end
    d = config_to_dict(cfg)
    d["radiation"]["edges_ev"] = [0.8,11.2,13.6,24.6,54.4]
    @test_throws ArgumentError validate_config(config_from_dict(d))
end
end
