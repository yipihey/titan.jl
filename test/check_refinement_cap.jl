using Test
include("../scripts/refine_cloud_step.jl")

@testset "Reaching Run 57 step 41 inside Run 58 step 45" begin
    start = (13909516031742.059,3.4332275390625e-5)
    end_clock = (14130316376957.57,-0.000392913818359375)
    dt = 220800345215.5113
    @test Titan.State.clock_after(start...,dt)==end_clock
    half = Titan.State.clock_after(start...,dt/2)
    @test Titan.State.clock_after(half...,dt/2)==end_clock
    @test refinement_cap(start,end_clock,Inf,1e-4,true)==dt
    @test_throws "exact window" refine_cloud_step(nothing,"","",1,[1];exact_window=true)
    @test_throws "exact window" refine_cloud_step(nothing,"","",1,[1];exact_window=true,window_s=dt,target_step=true)
end

@testset "A trial step one ulp short must leave a feasible remainder" begin
    # Run 57, step 260 to the first quarter of 261. The nominal
    # duration fits but the controller proposed the preceding Float64.
    start = (1.3741890106815038e14,0.0032348311628993542)
    duration = 1114.2498386225475
    proposed = prevfloat(duration)
    target = Titan.State.clock_after(start...,duration)
    short = Titan.State.clock_after(start...,proposed)
    @test short < target < Titan.State.clock_after(short...,1e-4)
    @test refinement_cap(start,target,duration,1e-4,true) == duration
    half = refinement_cap(start,target,proposed,1e-4,true)
    @test half == duration/2
    mid = Titan.State.clock_after(start...,half)
    @test Titan.State.clock_after(mid...,half) == target
    # An exactly dt_min-sized remainder is admissible.
    @test refinement_cap((0.,0.),(2.,0.),1.,1.,true) == 2.
    @test_throws ErrorException refinement_cap((0.,0.),(1.5,0.),1.,1.,true)
end

@testset "A backward Euler step has no intermediate TR state" begin
    for flags in ((;convection=true),(;shells=true),(;momentum_face=2),(;save_stage=true),
                  (;save_substeps=true),(;observe=identity))
        @test_throws "TR stage diagnostics" refine_cloud_step(nothing,"","",1,[1];allow_be=true,flags...)
    end
    stale = (;mode=:be_fallback,h2=(;midpoint=1.))
    @test_throws "Unexpected midpoint" refinement_energy(nothing,nothing,nothing,nothing,nothing,stale)
end

@testset "Split only unresolved free refinement targets" begin
    start = (1.374158494203107e14,0.005987662822008133)
    goal = (1.374158830897316e14,0.0005992650985717773)
    rounded = 3.3669420885236606e7
    @test Titan.State.clock_after(start...,rounded) == (goal[1],goal[2]+2.0^-28)
    @test refinement_cap(start,goal,Inf,1e-4,false) == rounded
    @test refinement_cap(start,goal,rounded/3,1e-4,true) == rounded
    @test_throws ErrorException refinement_cap(start,goal,Inf,rounded,true)
    # A half-ulp error can land on either side of the intended clock.
    for target in (goal,(goal[1],goal[2]+2.0^-27))
        first = refinement_cap(start,target,Inf,1e-4,true)
        @test first == rounded/2
        mid = Titan.State.clock_after(start...,first)
        @test start < mid < target
        last = refinement_cap(mid,target,Inf,1e-4,true)
        @test Titan.State.clock_after(mid...,last) == target
    end
end
