include("test_primordial_cell.jl")
include("../scripts/primordial_trbdf2.jl")
import .PrimordialTR as TR
import .MolecularInventory as MI

@testset "Finite molecular ions in both stages" begin
    cols=(0.,0.,0.)
    x=example(900.,1.e-22,1.e-4,1.e-3,1.e-7,1.e-13,1.e6)
    z=TR.inventory(x.d,(nHm=0.,nH2p=0.))
    @test_throws ArgumentError TR.attempt(x,cols,z,-x.E .- 1.,x.E)
    @test_throws ArgumentError TR.attempt(x,cols,z,x.E,[1.])
    for _ in 1:2
        a=TR.attempt(x,cols,z,x.E,x.E)
        @test a.failure===nothing
        @test minimum(a.internal)>0
        @test a.history==TR._cb.(a.internal,z)
        @test a.tr.prior==TR.ion_pair(z)
        @test a.bdf.prior==TR.ion_pair(a.history)
        @test maximum(abs,a.tr.result.defects)<=64eps()
        @test maximum(abs,a.bdf.result.defects)<=64eps()
        z=a.bdf.z
    end
    # A signed history enters the raw balance without a sign change.
    # Its contribution to the backward error scale is positive.
    minus=setindex(z,-z[10],10)
    f(v)=Cell.residual(merge(x,(d=TR.material(x.d,v),)),cols,TR.ion_pair(v),
                        z[SVector{10}(1:10)];both_endpoints=true)
    u,v=f(z),f(minus)
    @test u.scales==v.scales
    @test v.raw[10]-u.raw[10] ≈ 2z[10]/x.interval[1]
    @test_throws ArgumentError TR.attempt(x,cols,minus,x.E,x.E)
    @test TR.atomic_guess(z)[1] == z[1]+z[11]+2z[12]
    @test TR.atomic_guess(z)[2] ≈ z[2]+z[11]-z[12]
    @test TR.atomic_guess(z)[3:10] == z[3:10]
    for j0 in (z[10],-z[10])
        r=f(setindex(z,j0,10))
        t=TR.helium_direction(r,j0,x.interval[1])
        @test t.raw[1:9]==r.raw[1:9] && t.defects==r.defects
        @test sign(t.raw[10])==sign(r.raw[10])
    end
    a=TR.attempt(x,cols,z,x.E,x.E)
    @test TR.attempt(x,cols,z,x.E,x.E;retry=true)==a
    @test !a.tr.retried && !a.bdf.retried
end

@testset "He²⁺ logarithmic direction at extreme ratios" begin
    function direction(j,prod)
        raw=zero(SVector{10,Float64})
        r=(;raw,d=(nHepp=j,),gross=(He2=(prod,0.),))
        TR.helium_direction(r,0.,1.).raw[10]
    end
    @test direction(1.,1.)==0.
    @test direction(1e200,1e-200) ≈ 400log(10.)
    @test direction(1e-200,1e200) ≈ -400log(10.)
end

@testset "Only invalid trial scales are recoverable" begin
    y=SVector(1.,1.)
    @test MI.trial_step(x->throw(MI.InvalidKineticScale()),y,2y,1.)===nothing
    @test_throws ArgumentError MI.trial_step(x->throw(ArgumentError("bad inputs")),y,2y,1.)
    @test_throws MI.InvalidKineticScale MI.invert(x->throw(MI.InvalidKineticScale()),y,eps())
end
