include("test_local_energy.jl")
include("../scripts/reacting_flow.jl")
import .ReactingFlow as Flow

@testset "Directed transport in a spherical mass column" begin
    @test_throws ArgumentError Flow.ordering([1.,0.])
    @test_throws ArgumentError Flow.ordering([0.,NaN])
    @test_throws ArgumentError Flow.ordering([0.])
    for signs in Iterators.product(ntuple(_->(-1.,0.,1.),5)...)
        f=[0.,signs...]
        order=Flow.ordering(f)
        @test sort(order)==1:5
        rank=invperm(order)
        for k in 2:5
            @test f[k]*(rank[k]-rank[k-1])>=0
        end
    end
    # Show the storage transformation for an arbitrary transported
    # quantity independently of the chemistry. Cover two donors, two
    # receivers, and a single cell with or without through flow.
    a=(rho=2.,energy=-2.,totals=SVector(3.,1.,1.,0.),z=SVector(4.,7.))
    b=merge(a,(rho=3.,energy=4.,z=SVector(2.,5.)))
    c=merge(a,(rho=1.,energy=8.,z=SVector(3.,6.)))
    @test_throws ArgumentError Flow.history(a,1.,-1.,0.,b,c)
    for l in (-2.,0.,2.), r in (-3.,0.,3.)
        h=Flow.history(a,8.,l,r,b,c)
        @test h.mass/h.rho ≈ 8/a.rho
        @test h.totals ≈ a.totals
        @test (h.z/h.rho)*h.weight ≈ 8*a.z/a.rho+max(l,0.)*b.z/b.rho+max(-r,0.)*c.z/c.rho
        @test h.energy*h.weight ≈ 8*a.energy+max(l,0.)*b.energy+max(-r,0.)*c.energy
        @test h.dv*h.weight ≈ r/(r>=0 ? h.rho : c.rho)-l/(l<=0 ? h.rho : b.rho)
    end
end

@testset "Zero-flux limit at fixed gas energy" begin
    rho=1.e-22
    x=merge(example(900.,rho,1.e-4,1.e-3,1.e-7,1.e-13,1.e6),(;rho))
    d=x.d
    z=TR.inventory(d,(nHm=0.,nH2p=0.))
    cols=(0.,0.,0.)
    gas=Cell.thermo(x,cols,d,TR.ion_pair(z),0.;neutral_reference=true)
    totals=SVector(d.nH_tot,d.nD_tot,d.nHe_tot,0.)/rho
    old=(;rho,x.T,gas...,z,totals)
    dt=x.interval[1]
    a=Flow.step([x],[old],[1.],[0.,0.],[x.E],old,dt)
    b=TR.stage(x,cols,z,z,dt,x.E,64eps();target=Cell.PressureWork(gas.energy,0.,gas.pressure,0.,true))
    @test a.pass==1 && a.error==0
    @test isapprox(a.new[1].T,b.result.T;rtol=128eps())
    @test all(isapprox.(a.new[1].z,b.z;rtol=128eps()))
    @test_throws ArgumentError Flow.step([x],[old],[1.],[0.,0.],[x.E],old,0.)
    # With two inflows the middle shell depends on both updated donors.
    # Compare exact reuse with the same equations evaluated on every pass.
    args=(fill(x,3),fill(old,3),ones(3),[0.,0.01,-0.01,-0.02],fill(x.E,3),old,dt)
    full=Flow.step(args...;reuse=false)
    cached=Flow.step(args...)
    @test full.new==cached.new && full.defect==cached.defect
    @test full.solves==3*full.pass && cached.solves<full.solves
    @test_throws ErrorException Flow.step(args...;maxiter=1)
    @test_throws DimensionMismatch Flow.step(args...;prescribed_energy=[old.energy])
    @test_throws ArgumentError Flow.step(args...;prescribed_energy=fill(NaN,3))
    fixed=Flow.step(args...;prescribed_energy=fill(old.energy,3))
    @test all(abs(r.energy-old.energy)<=64eps()*d.nH_tot*Cell.K_BOLTZ*x.T/rho for r in fixed.new)
end

@testset "Conserved neutral energy reference" begin
    for (T,rho) in ((267.,1.e-22),(4500.,1.e-5),(50000.,0.08))
        # Exercise every H and D carrier, with one differentiated
        # inventory and with only the excitation energy differentiated.
        x=example(T,rho,0.2,0.1,0.1,0.01,1.)
        d=x.d
        h=d.nH_tot
        hm,mp=0.01h,0.02h
        function test_energy(t,excitation_only,shifted)
            p=excitation_only ? d.nHp : d.nHp*t
            state=merge(d,(nH=d.nH-hm-2mp,nHp=p))
            a=Cell.gas(rho,T,state,(nHm=hm,nH2p=mp),0.,t*rho,0.;neutral_reference=shifted)
            count=state.nH+p+2d.nH2+hm+2mp+d.nD+d.nDp+2d.nHD
            SVector(a.energy,a.pressure,count)
        end
        for mode in (false,true)
            for f in (g->g(1.),g->ForwardDiff.derivative(g,1.))
                u,p,c=f(t->test_energy(t,mode,false))
                v,q,_=f(t->test_energy(t,mode,true))
                du=-Titan.FreeEnergyEOS.E0_H*c/rho
                @test p==q
                @test abs((v-u)-du)<=32eps()*max(abs(u),abs(v),abs(du))
            end
        end
    end
end
