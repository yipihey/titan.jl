using Test
include("../scripts/cloud_heat_exchange.jl")
using Titan.TDC: tdc_ay, tdc_ay_kw

@testset "Radiation heating and the two limits of the eddy loss" begin
    T = 600.0
    rho = 2e-16
    ell,g,delta,hp,cp = 2e9,1e-13,1.,1e20,1e8
    # Isotropic grey bath with fixed absorption and coherent scattering.
    # The material energy source must be independent of scattering.
    probe(t,abs,scat) = heat_terms((;emiss=fill(AC_CGS*abs*t^4,1,1),
                                    kap_E=fill(abs,1,1),sig_s_m=fill(scat,1,1),
                                    Λ_line=zeros(1,1)),
                                  (;E=fill(AC_CGS*T^4/C_LIGHT,1,1),rho=[rho]),1)
    function eddy(abs,scat)
        a,U = tdc_ay(ell,g,delta,hp,cp,rho,abs+scat,T)
        U*cp*a/(AC_CGS*T^3*ell)
    end
    for abs in (0.,1e-4), scat in (0.,9e-4)
        sample(t,d) = (;p=t*d,rates=probe(t*T,abs,scat))
        @test sum(sum,sample(1.,1.).rates) ≈ 0 atol=eps(AC_CGS*T^4*1e-4)
        for h in (2.0^-11,2.0^-12)
            # The central difference of t⁴ is exactly 4t³(1+h²).
            columns = heat_columns(sample,T,h)
            response = columns.isochoric
            @test columns.delta == 1
            @test response == columns.isobaric
            @test only(response.emission) ≈ abs*(1+h^2) rtol=2e-12
            @test iszero(only(response.absorption))
            @test iszero(only(response.lines))
        end
        @test eddy(abs,scat) ≈ abs+scat
        if scat>0
            @test eddy(abs,scat)>abs
        end
    end
    # With p ∝ ρT and emission per gram ∝ ρT⁴, the log slope at
    # fixed gas pressure is three instead of four.
    radiator(t,d) = (;p=t*d,rates=(;emission=[AC_CGS*T^4*d*t^4]))
    h = 2.0^-12
    columns = heat_columns(radiator,T,h)
    @test only(columns.isochoric.emission) ≈ 1+h^2
    @test only(columns.isobaric.emission) ≈ 0.75+h^2
    @test_throws ErrorException heat_columns((t,d)->radiator(t,1.),T,h)
    # Diffusion in optically thick material uses transport extinction.
    thick = (ell,g,delta,hp,cp,1.,0.4,T)
    @test last(tdc_ay(thick...)) ≈ last(tdc_ay_kw(thick...))
    @test_throws ArgumentError heat_columns(identity,T,0.)
    @test_throws ArgumentError heat_columns(identity,0.,0.01)
end
