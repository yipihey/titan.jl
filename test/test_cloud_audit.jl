module CloudAuditChecks
using Test
include("../scripts/initial_bath.jl")

@testset "Read only a published prefix" begin
    @test reference_step("--reference-step=93") == 93
    for arg in ("0","-1","one","")
        @test_throws ErrorException reference_step("--reference-step="*arg)
    end
    @test_throws ErrorException cloud_cli(["--reference-step=3","--reference-step=4","out","a","b"])
    @test epoch_selection("--at-time=1e1") == (nothing,10.)
    for arg in ("0","-1","one","NaN","Inf","")
        @test_throws ErrorException epoch_selection("--at-time="*arg)
    end
    for flags in (["--at-time=10","--reference-step=2"],["--at-time=10","--at-time=11"])
        @test_throws ErrorException cloud_cli([flags...,"out","a","b"])
        @test_throws ErrorException audit([flags...,"out","a","b"])
    end
    mktempdir() do dir
        prob = Titan.ABN02.production(:z19;nz=12)
        Experiment.initialize(dir,prob)
        mkdir(joinpath(dir,"ck"))
        for k in 0:2
            prob.st.step = k
            prob.st.time = 10.0*k
            Experiment.checkpoint(dir,prob.st,prob.cfg)
        end
        latest = read(joinpath(dir,"latest.toml"))
        snapshot = cloud_snapshot(dir,1)
        @test snapshot.prefix && snapshot.st.time == 10
        @test cloud_snapshot(dir).st.time == 20
        @test_throws ErrorException cloud_snapshot(dir,3)
        @test read(joinpath(dir,"latest.toml")) == latest
        ledger = joinpath(dir,"solver.csv")
        write(ledger,"step,time_s\n1,10\n2")
        @test only(rows(ledger,1))["time_s"] == "10"
        @test_throws ErrorException rows(ledger)
        write(ledger,"step,time_s\n1,10\n2,20\n3")
        @test cloud_snapshot(dir;at_time=10.).st.time == 10.
        @test cloud_snapshot(dir;at_time=20.).prefix
        @test_throws ErrorException cloud_snapshot(dir;at_time=nextfloat(10.))
        @test_throws ErrorException cloud_snapshot(dir,1;at_time=10.)
        write(ledger,"step,time_s\n1,10\n2,10\n")
        @test_throws ErrorException cloud_snapshot(dir;at_time=10.)
        write(ledger,"step,time_s\n1,11\n2,20\n")
        @test_throws ErrorException cloud_snapshot(dir;at_time=11.)
        @test read(joinpath(dir,"latest.toml")) == latest
        cp(joinpath(dir,"ck","ck_000000000.h5"),joinpath(dir,"ck","ck_000000001.h5");force=true)
        @test_throws ErrorException cloud_snapshot(dir,1)
    end
end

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
