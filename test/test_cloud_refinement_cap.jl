using Test, Titan
include("../scripts/cloud_refinement.jl")

@testset "Exact two-part comparison schedules" begin
    # Run 60 from 337 to 338 with the corrected chemistry proposal.
    start = (1.3733304547179405e14,-0.004862907671849825)
    goal = (1.373330454832937e14,0.007768767465677229)
    h = 11499.668881675138
    proposed = 11499.579658258268
    cap(dt;free=true,minimum=0.0) = refinement_cap(start,goal,dt,minimum,free;balanced=true)
    advance = Titan.State.clock_after
    @test advance(start...,h)==goal
    @test refinement_cap(start,goal,proposed,0.0,true)==h
    @test cap(proposed)==h/2
    @test advance(advance(start...,cap(proposed))...,h/2)==goal
    @test cap(h)==cap(2h)==h
    @test cap(h/2)==h/2
    @test cap(prevfloat(h/2))==h
    @test cap(proposed;free=false)==h
    @test_throws ErrorException cap(proposed;minimum=nextfloat(h/2))
    # With a two-part remainder, blindly halving the rounded duration
    # can miss the exact target. Keep the ordinary proposal in that case.
    offgrid=(goal[1],nextfloat(goal[2]))
    @test refinement_cap(start,offgrid,proposed,0.0,true;balanced=true)==h
end
