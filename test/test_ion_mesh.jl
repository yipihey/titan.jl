# Rebuild the initial profiles and independently evaluate the recorded
# pressure and energy with the full overlying column at the final T.
include(joinpath(abspath(ARGS[1]),"test/ion_mesh.jl"))
using Test

function check_seed(source,boundary,tables,root)
    base,initial,cfg,data=clock_seed(source,boundary,tables,260)
    @test subdivide(base,initial,1,true)===(base,initial)
    @test_throws ErrorException subdivide(base,initial,0,true)
    @test_throws ErrorException subdivide(base,initial,2,true;band=1:12)
    cases=ARGS[2]=="flat" ? (("flat",2,false),) : (("t2",2,true),("t4",4,true))
    for (name,parts,linear) in cases
        meta=TOML.parsefile(joinpath(root,name,"step-1/checkpoint/latest.toml"))
        @test meta["contract"]["driver"]["ion_mesh"]==Experiment.digest(joinpath(ARGS[1],"test/ion_mesh.jl"))
        model,state=subdivide(base,initial,parts,linear)
        @test state.r[1]==state.u[1]==0
        @test all(>(0),diff(state.r))
        @test length(model.mass)==100+15*(parts-1)
        @test issorted(getproperty.(state.gas[1:10+15parts],:T);rev=true)
        cols=Flow.columns(state.gas,diff(state.r))
        for (k,s) in enumerate(state.gas)
            x=model.cells[k]
            @test x.T==s.T
            @test x.rho==s.rho
            @test x.interval[3]==state.r[k+1]-state.r[k]
            @test x.E==state.E[:,k]
            g=Cell.thermo(x,cols[k][1:3],TR.material(x.d,s.z),TR.ion_pair(s.z),
                          s.rho*s.totals[4];neutral_reference=true)
            @test g.energy==s.energy
            @test g.pressure==s.pressure
        end
        mktempdir() do tmp
            save_initial(joinpath(tmp,name),model,state)
            for file in ("start.csv","bath.csv")
                @test read(joinpath(tmp,name,file))==read(joinpath(root,name,"step-1",file))
            end
            contract=clock_contract(source,boundary,260,0.1)
            contract["driver"]["ion_mesh"]=Experiment.digest(joinpath(ARGS[1],"test/ion_mesh.jl"))
            contract["grid"]=Dict("parts"=>parts,"linear"=>linear,"band"=>collect(FRONT_BAND))
            n=count(startswith("step-"),readdir(joinpath(root,name)))-1
            checkpoint(i)=IonCheckpoint.read_checkpoint(joinpath(root,name,"step-$i","checkpoint"),contract)
            old=checkpoint(n)
            @test old.start==n && old.mass==model.mass
            target=280078.94998916204
            rate=IonClock.mechanical_rate(model,old.state)
            dt=IonClock.propose(old.clock,rate.peak,0.1,target)
            lines=Lines.H2Coupling(data,length(model.mass))
            candidate,held=moving_attempt(tmp,(;n,i=1,N=1,dt),model,old.state,lines,cfg,old.held)
            change=IonClock.changes(model,old.state,candidate,dt)
            @test change.peak<=0.1
            clock=IonClock.advance(old.clock,dt,target,change.peak)
            expected=checkpoint(n+1)
            @test isequal((candidate,held,dt,clock),(expected.state,expected.held,expected.dt,expected.clock))
            for file in readdir(tmp)
                isfile(joinpath(tmp,file)) || continue
                @test read(joinpath(tmp,file))==read(joinpath(root,name,"step-$(n+1)",file))
            end
        end
    end
end

@testset "Rebuild refined thermal states from checkpoint 260" begin
    @assert ARGS[2] in ("flat","thermal")
    check_seed(ARGS[3:end]...)
end
