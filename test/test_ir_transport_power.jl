using Test, ForwardDiff
include("../scripts/ir_transport_power.jl")

@testset "Equivalent IR face and energy rows" begin
    # Use dyadic weights and integer powers for exact arithmetic tests.
    old(x)=let (w,L,P,M)=x
        L-w*((1-w)*M+w*(L-P))
    end
    new(x)=ir_transport_power(x...)
    for i in 0:16, lab in (-8.,0.,4.), ray in (-3.,1.), mom in (-5.,7.)
        x=[i/16,lab,ray,mom]
        @test old(x)==new(x)
        @test ForwardDiff.gradient(old,x)==ForwardDiff.gradient(new,x)
    end
    # A rounded comoving background can swallow the entire thin signal.
    @test ir_transport_power(1.,1e20,1.,-3.)==1.
    @test ir_transport_power(0.,-7.,1e20,1e19)==-7.
    # Shared face power cancels between neighboring shells.
    p=ir_transport_power.([1.,0.5,0.,1.],[0.,4.,5.,2.],[0.,3.,4.,8.],[0.,-1.,2.,0.])
    @test sum(diff(p))==8.
    # A flux satisfying the mixed equation needs no row correction.
    @test ir_transport_power(0.25,4.,1.,-1.)==4.
end
