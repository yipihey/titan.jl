include("test_ion_motion.jl")
include("../scripts/experiment.jl")
include("../scripts/ion_checkpoint.jl")
include("../scripts/ion_clock.jl")
import .IonClock as IC

@testset "Mechanical proposals and independent thermal change" begin
    r=[0.,1.,2.]
    model=(;mass=[4π/3,28π/3],hydro=HydroConfig())
    cold=(rho=1.,pressure=2.,T=700.)
    state=(;r,u=zero(r),gas=fill(cold,2))
    @test IC.mechanical_rate(model,state).peak==0
    @test IC.propose(IC.initial,0.,0.1,3.)==3.
    @test IC.changes(model,state,state,1.).peak==0
    for slope in (-0.125,0.125)
        moving=merge(state,(u=slope*r,))
        @test IC.mechanical_rate(model,moving).peak≈3abs(slope)
    end
    # A pure temperature change still registers at fixed density and pressure.
    hot=merge(cold,(T=2cold.T,))
    change=IC.changes(model,state,merge(state,(gas=[cold,hot],)),1.)
    @test change==(peak=log(2.),zone=2,kind=:temperature)
    @test IC.propose(IC.initial,0.5,0.2,2.)≈0.4/sqrt(2.)
    clock=IC.advance(IC.initial,0.01,1.,0.2)
    @test IC.propose(clock,0.,0.2,1.)≈0.01/sqrt(2.)
    @test_throws ArgumentError IC.propose(clock,0.,0.,1.)
    @test_throws ArgumentError IC.advance(clock,1.,1.,0.)
end

@testset "Compensated time and exact checkpoint continuation" begin
    clock=(time=2.0^55,time_lo=0.,rate=1.)
    target=nextfloat(clock.time)
    next=IC.advance(clock,0.25,target,0.125)
    @test next.time==clock.time && next.time_lo==0.25
    dt=IC.propose(next,0.,0.5,target)
    @test dt==0.5/sqrt(2.)/next.rate
    last=IC.advance(next,target-clock.time-0.25,target,0.25)
    @test (last.time,last.time_lo)==(target,0.)
    gas=[(rho=1.,T=1.,energy=2.,pressure=1.,z=ones(SVector{12,Float64}),
          totals=ones(SVector{4,Float64}))]
    state=(;gas,r=[0.,1.],u=zeros(2),E=ones(6,1),F=zeros(6,2),ir_lo=[0.])
    point=(;state,held=[1.],start=1,dt=0.25,mass=[4π/3])
    mktempdir() do root
        contract=Dict("limit"=>0.2)
        for (label,p) in (("classic",point),("clock",(;point...,clock=next)))
            dir=joinpath(root,label)
            IonCheckpoint.write_checkpoint(dir,contract,p)
            @test isequal(IonCheckpoint.read_checkpoint(dir,contract),p)
            @test_throws ErrorException IonCheckpoint.read_checkpoint(dir,Dict("limit"=>0.1))
            open(joinpath(dir,"state.toml"),"a") do io
                println(io,"# damaged")
            end
            @test_throws ErrorException IonCheckpoint.read_checkpoint(dir,contract)
        end
    end
end
