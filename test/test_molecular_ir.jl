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

@testset "Molecular coefficients in the chemistry band Jacobian" begin
    cfg = TitanConfig()
    cache = Titan.LinearResponse.LRespCache(1)
    function probe(T::S, analytic) where S
        col() = zeros(S,6,1)
        mol = Vector{NTuple{2,S}}(undef,1)
        E = fill(S(1e-30),6,1)
        E[1] = S(6.67e-8)
        x = reshape(S[1e-5,.001,1e-8,1e-12,2e-5,.005],6,1)
        g = Titan.Residuals._eval_chem_rad_block!(
            col(),col(),zeros(S,1),zeros(S,1),col(),col(),col(),col(),col(),mol,
            S[.75],S[.25],S[0.,2e9],S[2e-18],[T],E,x,cfg,6,6,true;
            analytic_h2=analytic,lcache=cache)
        @test g == 1
        only(mol)
    end
    # The band code uses a constant cache, a one-lane projection,
    # an 18-lane projection, or several merged projections.
    D = ForwardDiff.Dual{Nothing,Float64,20}
    seed(n) = D(350., ForwardDiff.Partials(ntuple(i -> i <= n ? 1. : 0.,20)))
    for analytic in (true,false)
        primal = probe(350.,analytic)
        @test all(>(0),primal)
        for n in (0,0,1,18,20)
            result = probe(seed(n),analytic)
            @test map(ForwardDiff.value,result) == primal
            if n==0
                @test all(x -> all(iszero,ForwardDiff.partials(x)), result)
            else
                for (i,x) in enumerate(result)
                    deriv = ForwardDiff.derivative(t->probe(t,analytic)[i],350.)
                    @test isfinite(deriv) && deriv != 0.
                    @test ForwardDiff.partials(x).values == ntuple(k -> k <= n ? deriv : 0.,20)
                end
            end
        end
    end
end
