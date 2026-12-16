include("test_ion_exchange.jl")
include("../scripts/ion_transport.jl")
using LinearAlgebra
using Titan.Config: RadiationConfig
import .IonTransport as RT

@testset "Spherical continuum, fixed exterior columns and angular factors" begin
    rho=1.e-6
    dt=1.e-3
    cells=[merge(example(T,rho,1.e-4,0.15,1.e-9,1.e-20,dt),(;rho)) for T in (6100.,6000.,5700.)]
    r=[0.,1.e9,2.e9,3.e9]
    rad=RadiationConfig()
    ot=get_opacity_table(6,rad.edges_ev)
    @test_throws AssertionError RT.geometry(r.+1,cells,ot,rad)
    @test_throws AssertionError RT.geometry(r,cells,ot,RadiationConfig(compton=true))
    m=RT.geometry(r,cells,ot,rad)
    @test sum(m.volume)≈4π*r[end]^3/3
    gas=map(cells) do x
        d=x.d
        z=TR.inventory(d,(nHm=0.,nH2p=0.))
        totals=SVector(d.nH_tot,d.nD_tot,d.nHe_tot,0.)/rho
        g=Cell.thermo(x,(0.,0.,0.),d,TR.ion_pair(z),0.;neutral_reference=true)
        (;rho,x.T,g...,z,totals)
    end
    old=(;gas,E=hcat(getproperty.(cells,:E)...),F=zeros(6,4),ir_lo=zeros(3))
    a=RT.forcing(m,old,dt)
    y=[SVector{17}(Cell.densities(x.d)...,x.T,x.E...) for x in cells]
    t=RT.evaluate(m,old,dt,a,y)
    @test iszero(t.F[:,1])
    # At isotropic equilibrium the high word is exactly the bath.
    # Perturb only the surface IR low word, in both directions.
    bath=copy(m.bath)
    bath[1]=y[end][12]
    outer=copy(t.fac.outer)
    outer[1]=0.5
    for tail in (-eps(bath[1])/4,0.,eps(bath[1])/4)
        @test bath[1]+tail==bath[1]
        p=RT.evaluate(merge(m,(;bath)),old,dt,a,y;
                      fixed=merge(t.fac,(;outer)),ir_lo=[0.,0.,tail])
        @test p.F[1,end]==RT.C_LIGHT*(tail/2)
        @test p.F[2:end,end]==t.F[2:end,end]
        @test p.F[:,1:end-1]==t.F[:,1:end-1]
    end
    for g in 1:6
        terms=t.div[g,:].*m.volume
        @test abs(sum(terms)-dt*t.power[g,end])<=8eps()*sum(abs,terms)
    end
    b=RT.blocks(m,old,dt,a,t,false)
    Z=zeros(17,17)
    A=[b.D[1] b.U[1] Z; b.L[1] b.D[2] b.U[2]; Z b.L[2] b.D[3]]
    delta=vec(RT.correction(b))
    @test maximum(abs.(A*delta.-vec(t.raw))./(abs.(A)*abs.(delta).+abs.(vec(t.raw))))<1e-11
    v=reshape(sin.(1.:51.),17,3)
    trial(z)=RT.evaluate(m,old,dt,a,[y[k].*exp.(z.*v[:,k]) for k in 1:3];
                         fixed=t.fac,columns=t.c).raw
    h=cbrt(eps())
    d=vec(trial(h)-trial(-h))/(2h)
    @test maximum(abs.(d-A*vec(v))./(abs.(A)*abs.(vec(v)).+vec(t.scale)))<1e-5

    tol,cap=1e-8,1e-6
    s=(T=500.,E=fill(1.e-20,6))
    x=merge(cells[1],s)
    q=(trial=x,dt=100.)
    weak(q,s,R,thermal)=RT.weak_lw(q,s,R,thermal,tol,cap)
    @test weak(q,s,1.e-18,1.)
    @test !weak(q,s,1.e-18,1.e-12)
    @test !weak(q,s,1.e-10,1.)
    @test !weak(q,merge(s,(T=10001.,)),0.,1.)
    bright=fill(1.,6)
    @test !weak(q,merge(s,(E=bright,)),0.,1.)
    @test !weak(merge(q,(trial=merge(x,(E=bright,)),)),s,0.,1.)
    @test !RT.accepted(t,a,tol,cap)
    # One small inward correction is not representable in the CMB
    # field's leading word. It must still enter storage exactly once.
    lo=zeros(1)
    step=zeros(17)
    step[12]=eps()/8
    trial_y=RT.update(y[1],step,1.,true,lo,1)
    @test trial_y==y[1]
    @test lo[1]≈-step[12]*y[1][12]
    defect=zeros(17,1)
    defect[14]=1.e-18
    z=(;states=[s],raw=defect,thermal=[1.],scale=fill(1.e-11,17,1),
        score=1.e-7,where=CartesianIndex(14,1))
    @test RT.accepted(z,[q],tol,cap)
    @test !RT.accepted(z,[q],tol,0.)
    defect[13]=1.e-18
    @test !RT.accepted(z,[q],tol,cap)
    defect[13]=0.
    defect[11]=1.e-18
    @test !RT.accepted(z,[q],tol,cap)
end
