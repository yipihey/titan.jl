include("test_local_substeps.jl")

function check_thermal(T,rho,hp,m,he,he2,dt;negative=Int[])
    x=merge(example(T,rho,hp,m,he,he2,dt),(;rho))
    cols=(0.,0.,0.)
    nn=0.
    z=TR.inventory(x.d,(nHm=0.,nH2p=0.))
    prior=TR.ion_pair(z)
    start=Cell.thermo(x,cols,x.d,prior,nn)
    target=(;start.energy,nn)
    @test_throws ArgumentError TR.attempt(x,cols,z,x.E,x.E;target=(;nn,energy=NaN))
    @test_throws ArgumentError TR.attempt(x,cols,z,x.E,x.E;target=(;start.energy,nn=-1.))
    a=TR.attempt(x,cols,z,x.E,x.E;target,retry=true)
    @test a.failure===nothing
    @test findall(<=(0.),a.internal)==negative
    @test isnothing(a.bdf) == !isempty(negative)
    clock=Ref(0.)
    function check(t,w,b)
        @test clock[]==t
        clock[]+=w
        @test minimum(b.internal)>0 && minimum(b.bdf.z)>0
        for part in (b.tr,b.bdf)
            verify_energy(part,x,cols,target)
        end
    end
    run=LS.advance(x,cols,z;target,tolerance=nothing,maxdepth=precision(Float64),record=check)
    @test clock[]==1
    @test isempty(negative) ? run.z==a.bdf.z : run.work.failed>0
end

function verify_energy(part,x,cols,target)
    (;rho,T)=x
    nn=target.nn
    r=part.result
    @test r.T>0 && r.pressure>0 && isfinite(r.energy)
    @test maximum(abs,r.defects)<=64eps()
    check=Cell.thermo(part.trial,cols,r.d,r.ions,nn)
    @test (check.energy,check.pressure)==(r.energy,r.pressure)
    @test abs(check.energy-target.energy)*rho/(x.d.nH_tot*Cell.K_BOLTZ*T)<=64eps()
    y=SVector(Cell.densities(r.d)...,r.T)
    v=SVector(1.,0.5,-0.75,-1.,0.3,-0.4,0.7,0.1,-0.9,0.2,0.5)
    trial=merge(part.trial,(;T))
    g(t)=Cell.thermal_residual(trial,cols,part.prior,y .* exp.(t .* v),target).raw ./ r.scales
    ad=ForwardDiff.derivative(g,0.)
    # Same fourth-order directional check as the isothermal balances.
    tol=128cbrt(eps())^2
    for h in (eps()^0.2,eps()^0.2/2)
        fd=(8*(g(h)-g(-h))-(g(2h)-g(-2h)))/(12h)
        for i in eachindex(ad)
            @test isapprox(ad[i],fd[i];atol=tol,rtol=tol)
        end
    end
end

@testset "Reaction and gas energy balances in both stages" begin
    check_thermal(900.,1.e-22,1.e-4,1.e-3,1.e-7,1.e-13,1.e6)
    check_thermal(3000.,1.e-6,1.e-10,0.8,1.e-12,1.e-24,1.e4;negative=[2,4,6])
end
