module RefinementClockChecks
using Test, Titan
using Titan.State: clock_after
include("../scripts/refinement_clock.jl")

@testset "Free refinement preserves both parts of Run 106 step 474" begin
    start = (1.365944543928202e14,0.0008426201529800892)
    goal = (1.365944548345767e14,0.004887440649326891)
    dt = 441756.5040448205
    @test goal[1]-start[1] != dt
    @test clock_after(start...,dt) == goal
    @test refinement_cap(start,goal,Inf,1e-4) == dt
    for n in (2,4,8)
        t = start
        for i in 1:n
            target = clock_after(start...,dt*i/n)
            t = clock_after(t...,refinement_cap(t,target,dt,1e-4))
            @test t == target
        end
        @test t == goal
    end
    # A near miss would otherwise leave a final interval below dt_min.
    @test refinement_cap(start,goal,prevfloat(dt),1e-4) == dt/2
end

@testset "Repeated high part and minimum duration" begin
    start = (2.0^47,0.)
    stop = clock_after(start...,0.001)
    @test start[1] == stop[1] && start < stop
    @test refinement_cap(start,stop,Inf,1e-4) == 0.001
    @test refinement_cap((0.,0.),(2.,0.),1.,1.) == 2.
    @test_throws ErrorException refinement_cap((0.,0.),(1.5,0.),1.,1.)
    @test_throws ErrorException refinement_cap((0.,0.),(0.5,0.),1.,1.)
end
end
