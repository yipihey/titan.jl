include("test_reacting_flow.jl")
include("../scripts/reacting_shells.jl")
include("../scripts/reacting_dynamics.jl")
import .ReactingDynamics as Dyn
import .ReactingShells as RS
using Titan.Config: HydroConfig
using Titan.Gravity: ExternalHalo
using Titan.Constants: G_NEWTON

@testset "Radiation energy on displaced spherical shells" begin
    r=[0.,1.,2.,4.,7.]
    E=[1. 2. 3. 20.; 6. 5. 4. 0.]
    p=Dyn.RadiationProfile(r,E)
    @test_throws ArgumentError Dyn.RadiationProfile([0.,1.,1.,4.,7.],E)
    @test_throws ArgumentError Dyn.RadiationProfile(r,-E)
    @test_throws ArgumentError Dyn.incident(p,2.,8.)
    @test Dyn.incident(p,2.,4.)==E[:,3]
    @test Dyn.incident(p,1.2,1.7)==E[:,2]
    @test Dyn.incident(p,0.,2.)≈(E[:,1]+7E[:,2])/8
    moved=[0.,0.25,1.8,5.3,7.]
    q=hcat([Dyn.incident(p,a,b) for (a,b) in zip(moved,moved[2:end])]...)
    @test isapprox(q*diff(moved.^3),E*diff(r.^3);rtol=8eps())
end

@testset "Spherical momentum and work with reacting gas" begin
    rho=1.e-22
    dt=1.e5
    x=merge(example(900.,rho,1.e-4,1.e-3,1.e-7,1.e-13,dt),(;rho))
    d=x.d
    z=TR.inventory(d,(nHm=0.,nH2p=0.))
    gas=Cell.thermo(x,(0.,0.,0.),d,TR.ion_pair(z),0.;neutral_reference=true)
    totals=SVector(d.nH_tot,d.nD_tot,d.nHe_tot,0.)/rho
    s=(;rho,x.T,gas...,z,totals)
    r=[0.,1.e13,2.e13,3.e13]
    u=[0.,-1000.,-5000.,-6000.]
    initial=(;r,u,gas=fill(s,3))
    mass=rho.*RS.volume.(r[1:end-1],r[2:end])
    dual=(mass[1:2]+mass[2:3])/2
    halo=ExternalHalo([4.e13,8.e13],[rho,rho])
    model=(;cells=fill(x,3),mass,dual,enclosed=[0.;cumsum(mass)],
           hydro=HydroConfig(),halo,outer=last(u))
    fields=fill(x.E,3)
    @test_throws AssertionError Dyn.step(model,initial,fields,0.)
    @test_throws ArgumentError Dyn.shell(model,initial,2,0.,-1.e10,x.E,(0.,0.,0.,0.),dt)
    t=Dyn.evaluate(model,initial,u,fields,dt)
    @test t.shells[1].heat==0 && t.shells[2].heat>0
    @test Dyn.evaluate(model,initial,copy(u),fields,dt,t).shells==t.shells
    a=Dyn.step(model,initial,fields,dt)
    @test a.error<=256eps() && a.builds>0
    @test_throws Dyn.MomentumFailure Dyn.step(model,initial,fields,dt;maxiter=0)
    @test Dyn.step(merge(model,(loss=zeros(3),)),initial,fields,dt).state==a.state
    # Signed power belongs in the material budget exactly once.
    loss=[1.,-1.,0.]
    coupled=Dyn.step(merge(model,(;loss)),initial,fields,dt)
    for (k,cell) in enumerate(coupled.shells)
        @test abs(cell.gas.energy-s.energy+cell.p*cell.dv-cell.heat/mass[k]+dt*loss[k])<=
              128eps()*d.nH_tot*Cell.K_BOLTZ*x.T/rho
    end
    b=a.state
    @test b.r[1]==b.u[1]==0 && b.u[end]==u[end]
    @test all(diff(b.r).>0)
    @test all(isapprox.(mass,getproperty.(b.gas,:rho).*RS.volume.(b.r[1:3],b.r[2:4])))
    @test a.shells[2].heat>0
    # Halo potential is quadratic inside the tabulated core.
    de=sum(mass[k]*(b.gas[k].energy-s.energy) for k in 1:3)
    mech=sum(dual[j-1]*((b.u[j]^2-u[j]^2)/2+
        G_NEWTON*(sum(mass[1:j-1])*(1/r[j]-1/b.r[j])+
        2π/3*rho*(b.r[j]^2-r[j]^2))) for j in 2:3)
    work=dt*last(u)*last(a.shells).right
    @test abs(de+mech+work)<=128eps()*sum(mass)*d.nH_tot*Cell.K_BOLTZ*x.T/rho
    @test Dyn.step(model,b,fields,dt).error<=256eps()
end
