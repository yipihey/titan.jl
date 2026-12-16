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
end

@testset "Only invalid trial scales are recoverable" begin
    y=SVector(1.,1.)
    @test MI.trial_step(x->throw(MI.InvalidKineticScale()),y,2y,1.)===nothing
    @test_throws ArgumentError MI.trial_step(x->throw(ArgumentError("bad inputs")),y,2y,1.)
    @test_throws MI.InvalidKineticScale MI.invert(x->throw(MI.InvalidKineticScale()),y,eps())
end
