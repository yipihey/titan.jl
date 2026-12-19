include("test_reacting_dynamics.jl")
include("../scripts/ion_exchange.jl")
using Titan.MultigroupOpacity: get_opacity_table
import .IonExchange as Exchange

@testset "Joint radiation and matter storage" begin
    rho=1.e-6
    x=merge(example(6000.,rho,1.e-4,0.15,1.e-9,1.e-20,10.),(;rho))
    d=x.d
    cols=(0.,0.,0.)
    z=TR.inventory(d,(nHm=0.,nH2p=0.))
    totals=SVector(d.nH_tot,d.nD_tot,d.nHe_tot,0.)/rho
    gas=Cell.thermo(x,cols,d,TR.ion_pair(z),0.;neutral_reference=true)
    s=(;rho,x.T,gas...,z,totals)
    ot=get_opacity_table(x.pt.ng,x.pt.edges_ev)
    @test_throws AssertionError Exchange.advance(x,cols,s,ot,Val(5))
    # This deliberately disequilibrated shell can fail a single ten
    # second solve. Subdivide failed steps and retain the whole history.
    bound=Ref(0.)
    function evolve(old,E,dt)
        trial=merge(x,(;E,interval=(dt,x.interval[2:3]...)))
        a=try
            Exchange.advance(trial,cols,old,ot,Val(6))
        catch err
            err isa MolecularInventory.NoConvergence && dt/2>eps(x.interval[1]) || rethrow()
            mid=evolve(old,E,dt/2)
            return evolve(mid.state,mid.E,dt/2)
        end
        @test all(>(0),a.E) && minimum(a.state.z)>0
        @test maximum(abs,a.r.defects)<=64eps()
        @test abs((a.state.energy-old.energy)*rho+sum(a.E.-E))<=
              65eps()*d.nH_tot*Cell.K_BOLTZ*old.T
        bound[]+=65eps()*d.nH_tot*Cell.K_BOLTZ*old.T
        @test a.state.z[11:12]==[a.r.ions.nHm,a.r.ions.nH2p]
        for i in eachindex(E)
            b=a.r
            terms=BigFloat.((a.E[i],-E[i],-b.emitted[i],b.absorbed[i],-b.lines[i]))
            @test abs(sum(terms))<=68eps()*sum(abs,terms)
        end
        a
    end
    first=evolve(s,x.E,x.interval[1])
    next=evolve(first.state,first.E,x.interval[1])
    @test abs((next.state.energy-s.energy)*rho+sum(next.E.-x.E))<=bound[]
end
