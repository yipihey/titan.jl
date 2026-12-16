using Test
include("../scripts/lw_stage_energy.jl")

@testset "Live LW budget" begin
    used=zeros(2)
    called=Ref(0)
    check()=(called[]+=1;true)
    # The accumulated change is a per-shell quantity. A different
    # shell can still use its own budget.
    @test stage_budget!(check,used,[1.,0.],1.)
    @test stage_budget!(check,used,[0.,0.75],1.)
    @test !stage_budget!(check,used,[eps(),0.],1.)
    @test !stage_budget!(check,used,[0.,Inf],1.)
    @test !stage_budget!(check,used,[NaN,0.],1.)
    @test called[]==2
    @test !stage_budget!(() -> false,used,[0.,0.25],1.)
    @test used==[1.,0.75]
    @test stage_budget!(check,used,[0.,0.25],1.)
    @test used==ones(2)
    @test band_change(10.,0.,1.,1.)==0
    a=band_change(10.,1.,1.,1.)
    b=band_change(1e4,1.,1.,1.)
    @test 0<b<a<Inf
    @test a==band_change(10.,0.5,-1.,2.)
    @test b==band_change(1e4,1.,0.5,2.)
    for (T,x2) in ((prevfloat(10.),1.),(nextfloat(1e4),0.),(100.,-eps()),(100.,nextfloat(1.)))
        @test band_change(T,x2,0.,1.)==Inf
    end
end
