include("test_primordial_trbdf2.jl")
include("../scripts/local_substeps.jl")
import .LocalSubsteps as LS

@testset "Local chemical timesteps" begin
    cols=(0.,0.,0.)
    x=example(900.,1.e-22,1.e-4,1.e-3,1.e-7,1.e-13,1.e6)
    z=TR.inventory(x.d,(nHm=0.,nH2p=0.))
    @test_throws ArgumentError LS.advance(x,cols,z;tolerance=0.,maxdepth=3)
    @test_throws ArgumentError LS.advance(x,cols,z;tolerance=nothing,maxdepth=-1)
    @test_throws ArgumentError LS.advance(x,cols,z;tolerance=nothing,maxdepth=54,check_internal=true)
    @test LS.check_split(0.,2.0^-60)==2.0^-61
    @test_throws LS.Unresolved LS.check_split(0.5,2.0^-53)
    q(t)=SVector(t^2,t,1.)
    @test LS.at_internal(q(0.),q(0.5),q(1.)) ≈ q(TR.GAMMA)
    @test_throws LS.Unresolved LS.advance(x,cols,z;tolerance=1.,maxdepth=0)
    input=copy(x.E)
    whole=LS.advance(x,cols,z;tolerance=nothing,maxdepth=0)
    @test whole.z == TR.attempt(x,cols,z,x.E,x.E).bdf.z
    @test whole.work.accepted == whole.work.attempts == 1
    @test LS.inventory_error(x.d,whole.z,whole.z)==0
    @test LS.inventory_error(x.d,setindex(whole.z,2whole.z[2],2),whole.z)==1
    @test LS.inventory_error(x.d,setindex(whole.z,2whole.z[10],10),whole.z) < 1
    # Reject only the parent, including a successful provisional right
    # solve. Both children must follow the refined left solution.
    calls=Ref(0)
    metric=(d,a,b)->((calls[]+=1)==1 ? 2. : 0.)
    pieces=Tuple[]
    record=(t,w,a)->push!(pieces,(t,w,a.bdf.z))
    split=LS.advance(x,cols,z;tolerance=1.,maxdepth=2,metric,record)
    @test split.work.inaccurate==1 && split.work.failed==0
    @test split.work.accepted==length(pieces)==4
    @test split.work.attempts==8
    quarter=merge(x,(interval=(x.interval[1]/4,x.interval[2:3]...),))
    current=z
    for i in 1:4
        current=TR.attempt(quarter,cols,current,x.E,x.E).bdf.z
        @test pieces[i]==((i-1)/4,0.25,current)
    end
    @test split.z==current
    @test x.E==input
end
