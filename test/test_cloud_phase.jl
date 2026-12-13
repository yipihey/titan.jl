using Test
include("../scripts/cloud_phase.jl")

@testset "Harmonic pressure perturbation" begin
    for (T,rad) in ((1.,false),(1e4,true),(1e7,true)), ω in (0.,0.25,1.,1e4)
        # As in the first-law test, only one delayed excitation changes e.
        d = (;ρ=1.,T,p=1.,dp=[1.,1/T,0.,0.],du=[0.,1.5/T,1.,0.],
             dS=[0.5 0.25/T -1. 0.; 0. 0. 0. -2.])
        x = forced_parcel(d,ω;radiation=rad)
        pr = rad ? A_RAD*T^4/3 : 0.
        response = 1/(1+im*ω)
        slope = (1 + 4pr - 0.5response)/(1.5 + 12pr + 0.25response)
        gamma = (1 + (1+4pr)*slope)/(1+pr)
        @test x.compliance ≈ inv(gamma) rtol=32eps()
        @test x.nad ≈ slope/gamma rtol=32eps()
        @test x.backward <= 32eps(BigFloat)
        if !rad && ω==1.
            @test abs(real(x.compliance) - inv(real(gamma))) > 1e-3
        end
    end
end
