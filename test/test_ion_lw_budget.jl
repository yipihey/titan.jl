using Test, Titan, StaticArrays
include("../scripts/molecular_inventory.jl")
include("../scripts/hydrogen_inventory.jl")
include("../scripts/primordial_cell.jl")
include("../scripts/primordial_trbdf2.jl")
include("../scripts/ion_exchange.jl")
import .IonExchange as Exchange

@testset "Weak-band allowance is local and reversible" begin
    tol=64eps()
    pt=Titan.PrimordialNet.DEFAULT_PHOTO_MG6
    g=pt.g_lw
    budget=1e-6
    old=fill(1.e-30,6)
    x=(;T=500.,d=(nH_tot=1.e15,),E=old,pt,interval=(1.e4,0.,1.))
    scales=setindex(ones(SVector{17}),1.e-30,11+g)
    raw=setindex(zero(scales),1.e-30,11+g)
    r=(;T=x.T,E=copy(old),scales,raw,defects=raw./scales)
    changed=Exchange.lw_defect(r,x,budget,tol)
    @test maximum(abs,changed.defects)<tol
    @test changed.raw==raw
    @test findall(changed.scales.!=scales)==[11+g]
    @test Exchange.lw_defect(r,x,0.,tol)===r
    @test Exchange.lw_defect(merge(r,(T=nextfloat(1.e4),)),x,budget,tol).scales==scales
    @test Exchange.lw_defect(r,merge(x,(T=prevfloat(10.),)),budget,tol)===r
    bright=fill(1.,6)
    @test Exchange.lw_defect(r,merge(x,(E=bright,)),budget,tol)===r
    @test Exchange.lw_defect(merge(r,(E=bright,)),x,budget,tol).scales==scales
    # Either a smaller thermal reservoir or a longer exposure must
    # reduce the admissible absolute residual.
    cold=Exchange.lw_defect(r,merge(x,(d=(nH_tot=1.e3,),)),budget,tol)
    long=Exchange.lw_defect(r,merge(x,(interval=(1.e9,0.,1.),)),budget,tol)
    @test cold.scales[11+g]<changed.scales[11+g]
    @test long.scales[11+g]<changed.scales[11+g]
    @test cold.scales[11+g]≈1.e3*Exchange.K_BOLTZ*x.T
end
