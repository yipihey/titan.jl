using Test, Titan, ForwardDiff
using Titan.Constants: A_RAD, C_LIGHT
using Titan.Residuals: _molecular_ir, _angular_coefficients
using Titan.H2Levels: h2_cooling_analytic
using Titan.PrimordialNet: hd_cooling
using Titan.FreeEnergyEOS: EOSConvergenceError

@testset "Molecular exchange in the angular closure" begin
    sp = (; nH=1e5, nH2=1e3, nHe=1e4, nHp=1., nHD=0.05)
    T, b, ne, ρ = 350., 0.9, 1., 2e-19
    B = A_RAD * T^4 * b
    hd(E) = hd_cooling(T, sp.nH, sp.nH2, sp.nHD, E, b)
    h2(E) = h2_cooling_analytic(T, sp.nH, sp.nH2, sp.nHe, sp.nHp, ne, E, b)
    @test hd(0.) > 0 && h2(0.) > 0
    for analytic in (false,true), deuterium in (false,true)
        expected(E) = (analytic ? h2(E) : 0.) + (deuterium ? hd(E) : 0.)
        net(E) = first(_molecular_ir(T, sp, ne, E, b, analytic, deuterium))
        for E in (0., B/2, B, 2B)
            loss, (j, α) = _molecular_ir(T, sp, ne, E, b, analytic, deuterium)
            @test loss == expected(E)
            @test j == expected(0.)
            @test α == j/(C_LIGHT*B)
            @test isapprox(loss, j-C_LIGHT*E*α; atol=4eps(j))
        end
        j, α = last(_molecular_ir(T, sp, ne, B, b, analytic, deuterium))
        @test isapprox(ForwardDiff.derivative(net,B), -C_LIGHT*α; rtol=4eps())
        # Equal Planck and path extinction isolate molecular detailed balance.
        κ = hd(0.)/(C_LIGHT*B*ρ)
        σ = 2κ
        χ, S = _angular_coefficients(ρ,T,B,κ+σ,κ,C_LIGHT*B*κ,σ,(j,α))
        @test χ == ρ*(κ+σ)+α
        @test isapprox(S, C_LIGHT*B/(4π); rtol=5eps())
    end
    # A group of zero Planck weight uses the same emission-only law.
    @test _molecular_ir(T,sp,ne,B,0.,false,true) == (hd(0.),(hd(0.),0.))
    @test_throws EOSConvergenceError _angular_coefficients(ρ,T,B,1.,-1.,1.,1.,(1.,2ρ))
end
