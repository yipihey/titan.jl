using Test
include("../scripts/cloud_hd_exchange.jl")

@testset "Frozen hydrogen exchange diagnostic" begin
    m = exchange_modes(1.,1.,1.,1.)
    @test m.equilibrium_HD == m.equilibrium_Dp == 1/3
    @test m.slow_s == 1. && m.fast_s == 1/3
    @test_throws ErrorException exchange_modes(0.,1.,1.,1.)
    for (a,b,c,d,e,f) in ((1.,2.,3.,4.,5.,6.), (1.,2.,3.,4.,0.,0.),
                          (2.e-11,1.e-3,1.e-6,1.e-13,1.e-18,1.e-14))
        # Direct solve for two zero derivatives and unit abundance.
        D,Dp,HD = [1. 1. 1.; a -(b+c) d; e c -(d+f)] \ [1.,0.,0.]
        pool = hd_stationary(a,b,c,d,e,f)
        @test [pool.D,pool.Dp,pool.HD] ≈ [D,Dp,HD]
        @test HD ≈ stationary_hd(a,b,c,d,e,f)
        @test stationary_hd(a,b,c,d,0.,0.) ≈ exchange_modes(a,b,c,d).equilibrium_HD
    end
    @test_throws ErrorException hd_stationary(0.,0.,0.,0.,0.,0.)
    @test_throws ErrorException hd_stationary(1.,1.,1.,1.,1.,-1.)
end
