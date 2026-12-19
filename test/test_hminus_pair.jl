using Test
using Titan
using ForwardDiff

@testset "Paired electron detachment in cold gas" begin
    net = Titan.PrimordialNet
    c = Titan.Constants
    # Direct dilute ground-state equilibrium, spin weight four.
    function equilibrium(T)
        z = log(4*(2π*c.M_E*c.K_BOLTZ*T/c.H_PLANCK^2)^1.5)
        (;lnK_Hm_noexp=z,lnK_Hm=z-c.CHI_HM_ERG/(c.K_BOLTZ*T))
    end
    pair(T) = net._hm_electron_pair(T,equilibrium(T),1.,1.)
    # Independent AAZN97 polynomial in electron volts and v1 reverse fit.
    function published(T)
        u = log(T/11605)
        exp(evalpoly(u,(-18.01849334,2.3608522,-0.28274430,0.0162331664,
            -0.0336501203,0.0117832978,-0.00165619470,0.000106827520,-0.00000263128581)))
    end
    inverse(T) = published(T)*exp(-equilibrium(T).lnK_Hm)
    slope = log(inverse(6000.)/inverse(3000.))/log(2.)
    for T in (1.,10.,23.,25.,54.5,100.,178.,500.,1000.,prevfloat(3000.),3000.,6000.,1.e4,1.e8)
        k,r = pair(T)
        @test k == net.k_hm_edetach(T)
        @test isfinite(r) && r>0
        # Roundoff from exponentiating rates with log magnitudes up to 420.
        @test r ≈ (T<3000 ? inverse(3000.)*(T/3000.)^slope : inverse(T)) rtol=2e-13
        if T>=3000
            @test k ≈ published(T) rtol=2e-13
        else
            deriv = ForwardDiff.derivative(t->last(pair(t)),T)
            @test T*deriv/r ≈ slope rtol=2e-13
        end
        if k>0
            @test log(k)-log(r) ≈ equilibrium(T).lnK_Hm atol=2e-13
        end
    end
    @test first(pair(10.))==0.
    @test first(pair(23.))>0.
    @test last(net._hm_electron_pair(23.,equilibrium(23.),1.,0.))==0.
    # A Maxwellian integral after removing threshold and phase space
    # must be nondecreasing with temperature for nonnegative cross sections.
    scaled(T) = log(first(pair(T)))+1.5*log(T)+c.CHI_HM_ERG/(c.K_BOLTZ*T)
    @test issorted(scaled.((15.,23.,30.,54.5,100.,178.,500.,1000.,3000.,6000.)))
end
