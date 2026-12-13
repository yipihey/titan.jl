using Test
using Titan.Constants: A_RAD
using Titan.PrimordialNet: hd_lte, hd_low, hd_cooling

@testset "HD rates, collider density and radiation balance" begin
    # Exact decimal log10 values at integer log10(T/K). LTE per molecule
    # from https://academic.oup.com/view-large/17316599 (Coppola table 1).
    # HD-H coefficient per collider from Grackle HDlow_rate, log10(T/1000 K)
    # https://github.com/grackle-project/grackle/blob/main/src/clib/rate_functions.c
    # At log10(T)=3 the sum of absolute LTE terms is < 1100. Allow
    # roundoff in the five multiply-add pairs and conversion out of log space.
    logtol = 12 * eps(Float64) * 1100
    for (T,lte,low) in ((10.,-26.037547,-30.422607488),
                        (100.,-20.802564,-24.626689828),
                        (1000.,-18.193241,-23.175780))
        @test log10(hd_lte(T)) ≈ lte atol=logtol
        @test log10(hd_low(T)) ≈ low atol=logtol
    end
    # At critical density the interpolated power is half its LTE value.
    # Compare three densities, including the high-density regime of Run 56.
    T, frac, nHD = 100., 0.5, 2.
    bath = A_RAD * T^4 * frac
    critical = 10.0^(-20.802564 + 24.626689828)
    for ratio in (0.01,1.,100.)
        rate(E) = hd_cooling(T,critical*ratio,0.,nHD,E,frac)
        loss = nHD * 10.0^(-20.802564) * ratio/(1+ratio)
        @test rate(0.) ≈ loss rtol=log(10.)*logtol
        @test iszero(rate(bath))
        @test rate(2*bath) == -rate(0.)
    end
end
