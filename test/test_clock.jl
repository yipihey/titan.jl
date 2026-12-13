module ClockChecks
using Test, Titan, HDF5
using Titan.State: clock_after, step_clock, remaining_time, before_target, target_cap
using Titan.IO: save_checkpoint, load_checkpoint

@testset "Short physical steps at late epochs" begin
    epoch = 136920778007622.75
    dt = 0.0076209822803399475  # first unrepresentable Run 33 retry
    @test epoch + dt == epoch
    @test clock_after(epoch,0.,dt) == (epoch,dt)
    t,lo = epoch,0.
    exact = BigFloat(t)
    for i in 1:10000
        # Binary fractions give an exact independent oracle for both halves.
        duration = ldexp(Float64(1+i%17),-16)
        old = (t,lo)
        t,lo = clock_after(t,lo,duration)
        exact += duration
        @test old < (t,lo) && t+lo == t && BigFloat(t)+lo == exact
    end
    @test remaining_time(epoch,-dt,epoch) == dt
    @test step_clock(epoch,-dt,dt/2,epoch) == (epoch,-dt/2)
    @test step_clock(epoch,-dt,dt,epoch) == (epoch,0.)
    @test target_cap(epoch,epoch,dt,1e-4;lo=-dt) == dt
    @test step_clock(epoch,dt,1.,Inf) == (epoch+1.,dt)

    st,cfg,_ = Titan.ABN02.production(:eulerian;nz=12)
    st.time,st.time_lo = epoch,-dt
    @test before_target(st,epoch)
    other = copy(st)
    other.time_lo = 0.
    @test !isequal(st,other) && !before_target(other,epoch)
    copyto!(other,st)
    @test isequal(st,other)
    mktempdir() do dir
        file = joinpath(dir,"late.h5")
        save_checkpoint(file,st,cfg)
        restored,_ = load_checkpoint(file)
        @test isequal(restored,st)
        h5open(file,"r+") do f
            attrs(f["meta"])["time_lo"] = 1.
        end
        @test_throws ErrorException load_checkpoint(file)
        h5open(file,"r+") do f
            delete_attribute(f["meta"],"time_lo")
            attrs(f)["format_version"] = "titan-v2.0"
        end
        legacy,_ = load_checkpoint(file)
        @test legacy.time == epoch && legacy.time_lo == 0.
    end
end
end
