module CloudAuditChecks
using Test
include("../scripts/initial_bath.jl")

@testset "Controlled cloud comparison" begin
    s = Titan.ABN02.production(:z19;nz=12).st
    other = deepcopy(s)
    @test isnothing(initial_difference(s,other,nothing))
    other.F[1,2] += 1
    @test_throws ErrorException initial_difference(s,other,nothing)
    @test_throws ErrorException initial_difference(s,other,:h2_pops)
    @test initial_difference(s,other,:F).max_abs == 1
    other.T[1] = nextfloat(other.T[1])
    @test_throws ErrorException initial_difference(s,other,:F)
    @test_throws ErrorException initial_difference(s,s,:T)
    other = deepcopy(s)
    other.F[1,2] = NaN
    @test_throws ErrorException initial_difference(s,other,:F)
    a = (;h2_pops=[1. 0.;0. 1.],rho=[1.,2.])
    b = (;h2_pops=[0.75 0.;0.25 1.],rho=[1.,2.])
    @test initial_difference(a,b,:h2_pops).max_column_L1 == 0.5
    c = merge(b,(;rho=nextfloat.(b.rho)))
    @test_throws ErrorException initial_changes(a,c,[:rho])
    @test_throws ErrorException initial_changes(a,c,[:h2_pops])
    @test_throws ErrorException initial_changes(a,c,[:h2_pops,:rho,:rho])
    @test_throws ErrorException initial_changes(a,merge(c,(;rho=[0.,2.])),[:h2_pops,:rho])
    changes = initial_changes(a,c,[:rho,:h2_pops])
    @test changes[1].max_relative_rho == eps()
    @test changes[2].changed == 2
    @test a.rho == [1.,2.] && c.rho == nextfloat.([1.,2.])
end

@testset "Single control variation" begin
    ref = Titan.ABN02.production(:z19;nz=12).cfg
    d = Titan.Config.config_to_dict(ref)
    d["convection"]["alpha_t"] = ref.convection.alpha_t/2
    trial = Titan.Config.config_from_dict(d)
    @test same_controls(ref,trial,:diffusion)
    @test !same_controls(ref,ref,:diffusion)
    @test !same_controls(ref,trial,nothing)
    @test !same_controls(ref,trial,:time)
    d["solver"]["dterr_rtol"] /= 2
    both = Titan.Config.config_from_dict(d)
    @test same_controls(trial,both,:time)
    @test !same_controls(ref,both,:time)
    @test !same_controls(ref,both,:diffusion)
    @test_throws ErrorException cloud_cli(["--vary-diffusion","--refine-time","out","a","b"])
    @test_throws ErrorException cloud_cli(["--vary-diffusion","--vary-initial=rho","out","a","b"])
    @test_throws ErrorException matched_clouds("",["",""];variation=:diffusion,vary_reservoir=true)
end

@testset "Explicit reservoir variation" begin
    boundary(;rho=1.,T=10.,u=-1.,rad=54.5) = BoundarySpec(outer_kind=:inflow,u_outer=u,
        rho_outer=rho,T_outer=T,T_rad_outer=rad)
    ref = boundary()
    @test isnothing(check_reservoir(ref,boundary(;T=12.,rho=2.)))
    @test_throws ErrorException check_reservoir(ref,boundary(;u=-2.))
    @test_throws ErrorException check_reservoir(ref,boundary(;rad=55.))
    @test_throws ErrorException check_reservoir(ref,boundary(;rho=0.))
    @test_throws ErrorException check_reservoir(ref,boundary(;T=NaN))
    @test_throws ErrorException check_reservoir(ref,BoundarySpec())
end
end
