module ComparisonChecks
using Test
include(joinpath(@__DIR__,"..","scripts","compare.jl"))

@testset "Retain both clock and field words in managed comparisons" begin
    # Run 102 step 1771. The free retry and the matched replay have
    # different endpoints despite rounding to the same Float64 time.
    a = (;time=1.3741073104006188e14,time_lo=-0.0016007954292831528)
    b = (;a...,time_lo=-0.0016007200067065241)
    @test a.time+a.time_lo == b.time+b.time_lo
    @test_throws ErrorException require_same_clock(a,b)
    @test_throws ErrorException require_same_clock(a,(;a...,time=nextfloat(a.time)))
    @test isnothing(require_same_clock(a,a))

    dunham = (;h2_spectrum=:dunham,h2_tables_sha256="")
    racppk = (;h2_spectrum=:racppk,h2_tables_sha256=Experiment.digest(Experiment.H2Inputs.TABLES))
    @test isnothing(prepare_spectrum(nothing,dunham,dunham))
    @test_throws "requires --h2-tables" prepare_spectrum(nothing,dunham,racppk)
    @test_throws "manifest differ" prepare_spectrum("",racppk,(;racppk...,h2_tables_sha256="other"))

    # Legacy files omit one or both tails. Also exercise the case of
    # cancellation between adjacent leading values and the two tails.
    d = eps()/4
    base = (;rho=[1.0],rho_lo=Float64[],E=ones(2,1),E_lo=zeros(0,1),T=[100.0])
    ir = (;base...,E_lo=fill(d,1,1))
    wide = (;base...,E_lo=reshape([d,-2d],2,1),rho_lo=[d])
    @test max_delta(base,ir,:E)==d
    @test max_delta(ir,wide,:E)==2d
    @test max_delta(wide,ir,:E)==2d
    @test max_delta(base,wide,:rho)==d
    @test density_delta(wide,base,1)==-d
    @test max_delta(wide,wide,:E)==0
    @test max_delta(wide,(;wide...,T=[99.0]),:T)==1
    adjacent = (;wide...,rho=[nextfloat(1.)],rho_lo=[-d])
    @test max_delta(wide,adjacent,:rho)==2d
end
end
