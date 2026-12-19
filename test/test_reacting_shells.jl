include("test_local_energy.jl")
include("../scripts/reacting_shells.jl")
import .ReactingShells as RS

@testset "Pressure work and molecular history on a moving shell" begin
    x=merge(example(900.,1.e-22,1.e-4,1.e-3,1.e-7,1.e-13,1.e6),(rho=1.e-22,))
    z=TR.inventory(x.d,(nHm=0.,nH2p=0.))
    cols=(0.,0.,0.,0.)
    gas=Cell.thermo(x,cols[1:3],x.d,TR.ion_pair(z),0.)
    old=(;x.T,x.rho,z,gas...)
    R=x.interval[3]
    base=(;x,nn=0.,mass=x.rho*RS.volume(0.,R))
    dt=x.interval[1]
    @test_throws ArgumentError RS.advance(base,old,R,R,x.E,cols,dt)
    @test_throws ArgumentError RS.advance(base,old,0.,R,x.E,cols,-dt)
    for b in (0.99R,R,1.01R)
        cell=RS.advance(base,old,0.,b,x.E,cols,dt)
        s=cell.state
        @test s.rho*RS.volume(0.,b) ≈ base.mass
        @test cell.part.prior==TR.ion_pair(z*(s.rho/x.rho))
        delta=BigFloat(cell.mean)*(1/big(s.rho)-1/big(x.rho))
        # Independent balance on the stored energies. Allow one rounding
        # of the new target plus the two divisions forming dv.
        bound=64eps()*x.d.nH_tot*Cell.K_BOLTZ*x.T/x.rho+eps(s.energy)/2+2eps()*abs(delta)
        @test abs(s.energy-old.energy+delta) <= bound
        @test sign(s.energy-old.energy)==sign(R-b) || b==R
        @test RS.area(R,b)*(b-R) ≈ RS.volume(0.,b)-RS.volume(0.,R)
        # A second reaction step must retain both eliminated species.
        second=RS.advance(base,s,0.,R,x.E,cols,dt)
        @test minimum(s.z)>0
        @test second.part.prior==TR.ion_pair(s.z*(second.state.rho/s.rho))
        @test maximum(abs,second.part.result.defects)<=64eps()
    end
end
