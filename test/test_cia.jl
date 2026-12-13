module CollisionInducedChecks
using Test, ForwardDiff, Titan
using Titan.Constants: H_PLANCK,C_LIGHT,K_BOLTZ,EV_ERG,SIGMA_SB
using Titan.PrimordialNet: get_photo_table
using Titan.MultigroupOpacity: get_opacity_table, register_cia!, eval_multigroup_opacity!
using Titan.MultigroupRad: planck_group_fracs!
import Titan.CollisionInduced as CIA

@testset "Binary absorption, LTE emission and line background" begin
    edges = [0.7551]
    pt = get_photo_table(2,edges)
    transitions = [(ν=1000C_LIGHT,), (ν=8000C_LIGHT,)]
    sha = repeat("a",64)
    @test_throws ArgumentError get_opacity_table(2,edges,repeat("b",64))
    ot = register_cia!(pt,transitions,sha) do points
        # Deliberately vary the opacity across a band. Use positive
        # affine temperature dependence to test both derivatives.
        function pair(scale)
            vals = scale .* (1 .+ points ./ 10000)
            CIA.PairSpectrum([500.,1500.],hcat(vals,2 .* vals))
        end
        CIA.Spectrum(pair(1e-44),pair(2e-44),pair(3e-44))
    end
    @test get_opacity_table(2,edges,sha) === ot
    @test get_opacity_table(2,edges).cia === nothing
    p = ot.cia
    n,h,he = 1e17, 2e16, 1e16
    T = 1000.
    σ = (n+2he+3h)*n*1e-44
    k(t) = CIA.absorption(p.spectrum,p.first_line,CIA.brackets(p.spectrum,t),n,he,h)
    @test k(T) ≈ 1.1*1.5*σ
    @test ForwardDiff.derivative(k,T) ≈ 1.1*σ/1000
    @test k(200.) == k(500.)
    @test k(2000.) == k(1500.)
    @test iszero(ForwardDiff.derivative(k,200.))
    band(t) = CIA.mean(p,pt,1,t,CIA.brackets(p.spectrum,t),n,he,h)
    # Symmetric differencing balances O(h²) truncation against eps/h.
    dt = cbrt(eps())*T
    @test ForwardDiff.derivative(band,T) ≈ (band(T+dt)-band(T-dt))/(2dt) rtol=sqrt(eps())
    x = (;T=[T],ρ=[1.],κ=zeros(2,1),emiss=zeros(2,1),edges,cia_sha=sha,n=([h],[n],[he]))
    field = Titan.Trbdf2._line_continuum(x,transitions)
    for (i,tr) in enumerate(transitions)
        ν = tr.ν
        @test field.χ[i,1] ≈ σ*1.5*(1+ν/C_LIGHT/10000)
        @test field.jν[i,1] ≈ field.χ[i,1]*2H_PLANCK*ν^3/C_LIGHT^2/expm1(H_PLANCK*ν/(K_BOLTZ*T))
    end
    @test_throws ErrorException Titan.Trbdf2._line_continuum(x,reverse(transitions))
    b = zeros(2)
    planck_group_fracs!(b,T,2,edges)
    ρ = 1e-6
    E = 4SIGMA_SB*T^4/C_LIGHT .* b
    function opacity(tab)
        R,P,A,j = ntuple(_->zeros(2),4)
        bg = (zeros(2),zeros(2))
        eval_multigroup_opacity!(R,P,A,j,ρ,T,E,b,h,1.,n,he,0.,0.,1.,0.,tab;line_background=bg)
        (;R,P,A,j,bg)
    end
    base = opacity(get_opacity_table(2,edges))
    full = opacity(ot)
    @test full.bg == (base.P,base.j)
    @test all(full.R .>= base.R)
    @test full.R[1] > base.R[1]
    @test full.P[1] - base.P[1] ≈ band(T)/ρ
    @test full.A - base.A ≈ full.P - base.P
    @test full.j - base.j ≈ C_LIGHT .* E .* (full.A .- base.A)
end
end
