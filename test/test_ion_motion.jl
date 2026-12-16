include("test_ion_line_transport.jl")
include("../scripts/ion_motion.jl")
import .IonMotion as Moving

@testset "Only failed proposals can be discarded" begin
    bad(x)=throw(RT.InvalidTransport(x))
    ind=CartesianIndex(12,3)
    @test isnothing(MI.kinetic_proposal(bad,ind))
    @test_throws RT.InvalidTransport bad(ind)
    @test_throws BoundsError MI.kinetic_proposal(first,Int[])
    @test MI.kinetic_proposal(+,2,3)==5
end

@testset "Algebraic balances have their own inventory target" begin
    t=(raw=zeros(17,3),scale=fill(2.,17,3))
    t.raw[14,3]=1.e-9
    @test iszero(Moving.inventory_error(t))
    for j in (1,2,5,8)
        t.raw[j,2]=-512eps()
        @test Moving.inventory_error(t)==256eps()
        t.raw[j,2]=0.
    end
end

@testset "Moving radiation moments and gas work" begin
    rho=1.e-6
    dt=10.
    n=10
    r=collect(0:n).*1.e9
    cells=[merge(example(6100.0 - 50*k,rho,1.e-4,0.15,1.e-9,1.e-20,dt),(;rho)) for k in 1:n]
    rad=RadiationConfig()
    continuum=RT.geometry(r,cells,get_opacity_table(6,rad.edges_ev),rad)
    mass=continuum.mass
    dual=(mass[1:end-1]+mass[2:end])/2
    halo=ExternalHalo([4.e13,8.e13],[rho,rho])
    hydro=(;mass,dual,enclosed=[0.;cumsum(mass)],hydro=HydroConfig(),halo,outer=0.)
    base=Moving.model(hydro,continuum)
    gas=map(cells) do x
        d=x.d
        z=TR.inventory(d,(nHm=0.,nH2p=0.))
        totals=SVector(d.nH_tot,d.nD_tot,d.nHe_tot,0.)/rho
        g=Cell.thermo(x,(0.,0.,0.),d,TR.ion_pair(z),0.;neutral_reference=true)
        (;rho,x.T,g...,z,totals)
    end
    old=(;r,u=zeros(n+1),gas,E=hcat(getproperty.(cells,:E)...),F=zeros(6,n+1),ir_lo=zeros(n))
    y=[SVector{17}(Cell.densities(x.d)...,x.T,x.E...) for x in cells]
    fixed=RT.evaluate(base,old,dt,RT.forcing(base,old,dt),y)
    still=Moving.trial(base,old,dt,old.u,y,old.ir_lo,base.rho)
    @test still.t.F≈fixed.F
    @test still.t.div≈fixed.div
    @test iszero(still.t.motion.work)
    u=[0.;1.e4.*sin.(1:n-1);0.]
    s=Moving.trial(base,old,dt,u,y,old.ir_lo,base.rho)
    @test s.m.r==r.+dt.*u./2
    @test s.m.rho.*s.m.volume≈mass
    @test iszero(s.t.motion.accel[[1,end]])
    @test_throws ArgumentError Moving.mesh(base,old,dt,-r)
    # Isolate work from transport and storage. Every internal radiation
    # force transfers power to its dual mass, counted in two half cells.
    src=zeros(6,n)
    zeroed=merge(old,(E=zeros(6,n),))
    p=RT.moving_work!(src,s.m,zeroed,s.t.states,s.t.fac,s.t.F,dt)
    transferred=dt.*dual.*s.m.v[2:n].*p.accel[2:n]
    work=src.*transpose(s.m.volume)
    @test abs(sum(work)-sum(transferred))<=64eps()*(sum(abs,work)+sum(abs,transferred))
    # Compare each column against an isolated perturbation. This also
    # checks that the six simultaneous stencils really are disjoint.
    raw=Moving.balances(s,dt)
    J=zeros(18,n,n)
    add(i,row,k,col,value)=(J[row,i,k]=value)
    Moving.velocity_columns(base,old,dt,s,raw,add)
    for k in 1:n-1
        v=copy(u)
        sound=sqrt((5/3)*s.t.states[k].pressure/s.m.rho[k])
        v[k+1]+=sqrt(eps())*min(sound,min(s.m.width[k],s.m.width[k+1])/dt)
        shifted=Moving.trial(base,old,dt,v,s.t.y,s.t.ir_lo,s.m.rho;fixed=s.t.fac,columns=s.t.c)
        @test J[:,:,k]≈(Moving.balances(shifted,dt).-raw)./(v[k+1]-u[k+1])
    end
end
