# Rebuild the initial profiles and independently evaluate the recorded
# pressure and energy with the full overlying column at the final T.
include(joinpath(abspath(ARGS[1]),"test/ion_mesh.jl"))
using Test

function check_seed(source,boundary,tables,root)
    base,initial,cfg,data=clock_seed(source,boundary,tables,260)
    @test subdivide(base,initial,1,true)===(base,initial)
    @test_throws ErrorException subdivide(base,initial,0,true)
    @test_throws ErrorException subdivide(base,initial,2,true;band=1:12)
    cases=if ARGS[2]=="vanleer"
        r=[0.,1.,3.]
        @test split_slope(:vanleer,r,[1.,2.,4.],2,.5,1.5,1.)==1.
        @test split_slope(:vanleer,r,[1.,4.,2.],2,.5,1.5,1.)==0.
        @test split_slope(:vanleer,r,[1.,2.,10.],2,0.,1.5,1.)==1.
        @test split_slope(:vanleer,r,[10.,2.,1.],2,.5,3.,1.)==-.5
        @test_throws ArgumentError split_slope(:unknown,r,[1.,2.,4.],2,.5,1.5,1.)
        (("v2",2,:vanleer),("v4",4,:vanleer))
    elseif ARGS[2]=="flat"
        (("flat",2,false),)
    elseif ARGS[2]=="thermal"
        (("t2",2,true),("t4",4,true))
    elseif occursin(r"^[tpvm][248]$",ARGS[2]) || ARGS[2]=="g8"
        method=Dict('t'=>true,'v'=>:vanleer,'p'=>:parabolic,'m'=>:molecular,'g'=>:graded)[first(ARGS[2])]
        ((ARGS[2],parse(Int,ARGS[2][2:end]),method),)
    else
        throw(ArgumentError("Unknown mesh case"))
    end
    for (name,parts,linear) in cases
        meta=TOML.parsefile(joinpath(root,name,"step-1/checkpoint/latest.toml"))
        @test meta["contract"]["driver"]["ion_mesh"]==Experiment.digest(joinpath(ARGS[1],"test/ion_mesh.jl"))
        model,state=subdivide(base,initial,parts,linear)
        @test state.r[1]==state.u[1]==0
        @test all(>(0),diff(state.r))
        # Two extra split parents in the graded grid, adding 1+3 cells.
        extra=linear===:graded ? 4 : 0
        @test length(model.mass)==100+15*(parts-1)+extra
        @test issorted(getproperty.(state.gas[1:10+15parts+extra],:T);rev=true)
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
            # The Python audit separately checks the requested limit on every step.
            limit=meta["contract"]["limit"]
            contract=clock_contract(source,boundary,260,limit)
            contract["driver"]["ion_mesh"]=Experiment.digest(joinpath(ARGS[1],"test/ion_mesh.jl"))
            contract["grid"]=Dict("parts"=>parts,"linear"=>linear!==false,"band"=>collect(FRONT_BAND))
            linear in (:vanleer,:parabolic,:molecular) && (contract["grid"]["limiter"]=String(linear))
            linear===:graded && (contract["grid"]["inner_grading"]="dyadic")
            n=count(startswith("step-"),readdir(joinpath(root,name)))-1
            checkpoint(i)=IonCheckpoint.read_checkpoint(joinpath(root,name,"step-$i","checkpoint"),contract)
            old=n==0 ? (;state,held=zeros(length(model.mass)),mass=model.mass,start=0,clock=IonClock.initial) : checkpoint(n)
            @test old.start==n && old.mass==model.mass
            target=n==0 ? 2476.578184710289 : 280078.94998916204
            rate=IonClock.mechanical_rate(model,old.state)
            dt=IonClock.propose(old.clock,rate.peak,limit,target)
            lines=Lines.H2Coupling(data,length(model.mass))
            candidate,held=moving_attempt(tmp,(;n,i=1,N=1,dt),model,old.state,lines,cfg,old.held)
            change=IonClock.changes(model,old.state,candidate,dt)
            @test change.peak<=limit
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
    check_seed(ARGS[3:end]...)
end
