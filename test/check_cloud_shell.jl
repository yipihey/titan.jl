using Test
include("../scripts/cloud_shell.jl")

@testset "Isobaric parcel at unit log temperature amplitude" begin
    # Monatomic ideal gas, with a passive species relaxing at unit rate.
    # With pressure P = rho R T + E/3, write q = E/(rho R T).
    # dln(rho)/dln(T) = -1-4q/3 and h = 5 R T/2 + 4 E/(3 rho).
    for T in (1.,1.e4), radiation in (false,true)
        rho,R = 2.,3.
        p = rho*R*T
        d = (;ρ=rho,T,p,dp=[R*T,R*rho,0.],du=[0.,1.5R,0.],dS=[0. 0. -1.])
        q = radiation ? A_RAD*T^4/p : 0.
        a = isobaric_response(d,0.;radiation)
        @test a.delta ≈ 1+4q/3 rtol=4eps()
        @test a.cp ≈ R*(2.5+4q/3*(4+a.delta)) rtol=8eps()
        # Unit change of the equilibrium fraction per K and a binding
        # energy of -10 per unit fraction. In phase response is 1/(1+ω²).
        d.dS[1,2] = 1.
        d.du[3] = -10.
        for omega in (0.,1.,2.)
            b = isobaric_response(d,omega;radiation)
            @test b.delta == a.delta
            @test only(b.amplitude) ≈ T/(1+omega^2)
            @test only(b.species_cp) ≈ -10/(1+omega^2)
            @test b.cp ≈ a.cp-10/(1+omega^2) atol=4eps(max(abs(a.cp),10.))
        end
    end
end
