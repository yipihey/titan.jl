module ClockChecks
using Test, Titan, HDF5
using Titan.State: clock_after, step_clock, remaining_time, before_target, target_cap
using Titan.IO: save_checkpoint, load_checkpoint

@testset "Lossless checkpoint matrices ($nz shells)" for nz in (12, 101)
    _,cfg,_ = Titan.ABN02.production(:z19; nz, transient_ir=true)
    st = Titan.State.SimState(nz,cfg; nnuc=19, nh2lev=63)
    st.ir_history[1] = -0.0
    st.ir_history[end] = -eps()
    st.h2_pops[end] = nextfloat(0.0)
    mktempdir() do dir
        path = joinpath(dir,"state.h5")
        save_checkpoint(path,st,cfg)
        restored,settings = load_checkpoint(path)
        @test settings == cfg
        @test isequal(restored,st)
        h5open(path) do f
            for name in ("Y_nuc","h2_pops","ir_history")
                ds = f["state/$name"]
                @test HDF5.ischunked(ds) == (nz == 101)
                if nz == 101
                    @test HDF5.API.h5d_get_storage_size(ds) < sizeof(getproperty(st,Symbol(name)))
                end
            end
        end
    end
end

@testset "Avoid a final interval below the solver minimum" begin
    # Run 36, fourth requested bin of the step 137 retry experiment.
    t, target = 4.324827962819013e10, 4.324827962819045e10
    proposal, dt_min = 0.0002911376953125, 1e-4
    @test target-(t+proposal) == 4eps(t) < dt_min
    for low in (0., eps(t)/4, -eps(t)/4)
        dt = target_cap(t,target,proposal,dt_min;lo=low)
        @test dt_min <= dt <= proposal
        hi,tail = step_clock(t,low,dt,target)
        last = remaining_time(hi,tail,target)
        @test dt_min <= last <= proposal
        @test step_clock(hi,tail,last,target) == (target,0.)
        @test BigFloat(t)+low+dt+last == BigFloat(target)
    end
    # Neither physical nor user limits may be increased to avoid a gap.
    @test target_cap(t,target,proposal,dt_min,dt_min) == dt_min
    @test target_cap(t,t+4eps(t),proposal,dt_min) == 4eps(t)
end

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
