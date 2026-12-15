# Verify that a one-clock replay really refines the entire trajectory.
using Test, Titan
include("../scripts/cloud_refinement.jl")
include("../scripts/cloud_window_steps.jl")

@testset "Replay clock subdivisions" begin
    # Individual durations are smaller than one ulp of the epoch.
    start = (;time=2.0^50,time_lo=0.,step=7)
    first = Titan.State.clock_after(_clock(start)...,1/16)
    stop = Titan.State.clock_after(first...,1/32)
    mktemp() do path,io
        println(io,"step,goal,time_s,time_lo_s,dt_s")
        println(io,join((8,1,first...,1/16),','))
        println(io,join((9,1,stop...,1/32),','))
        close(io)
        @test accepted_clocks(path,start,[stop],1;subdivide=2)==[first,stop]
        for n in (1,2,4)
            times = accepted_clocks(path,start,[stop],1;subdivide=n,warmup=false)
            @test length(times)==2n
            @test times[n]==first && last(times)==stop
            prev = _clock(start)
            for (i,t) in enumerate(times)
                dt = (i<=n ? 1/16 : 1/32)/n
                @test refinement_cap(prev,t,1.,1.e-4,true;balanced=true)==dt
                @test Titan.State.clock_after(prev...,dt)==t
                prev = t
            end
        end
        @test_throws ErrorException accepted_clocks(path,start,[stop],1;subdivide=3)
        @test_throws ErrorException accepted_clocks(path,start,[(stop[1],.2)],1;warmup=false)
    end
end
