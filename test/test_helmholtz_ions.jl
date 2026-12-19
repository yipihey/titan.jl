module TestHelmholtzIons

using Test, Titan, ForwardDiff, StaticArrays
import Titan.PrimordialNet as Net
import Titan.FreeEnergyEOS as EOS
using Titan.Constants: K_BOLTZ, CHI_HM_ERG, M_H, M_E, H_PLANCK, C_LIGHT

# The reference perturbations conserve H, He and net charge. The
# electron density is eliminated by f_total, not an extra free variable.
function check(T,n,dfrac,mpfrac; coulomb=true,hs=true)
    m,h,p,he,i,j,hm,mp,D,dp,hd = n .* (0.02,0.4,0.3,0.06,0.01,0.001,
                                        0.001,mpfrac,dfrac,dfrac/2,dfrac/3)
    e=p+i+2j+mp+dp-hm
    d=(;nH2=m,nH=h,nHp=p,nHe=he,nHep=i,nHepp=j,nD=D,nDp=dp,nHD=hd)
    function affinities(t)
        a=Net.helmholtz_constants(t,d,e,mp;coulomb,hs)
        SVector(log(m/h^2)+a.lnK_H2,log(p*e/h)-a.lnK_H,
                log(hm/(h*e))+a.lnK_Hm,log(mp/(h*p))+a.lnK_H2p,
                log(i*e/he)-a.lnK_He1,log(j*e/i)-a.lnK_He2)
    end
    function reference(t)
        function potential(y)
            a,b,c,l,f,g=n .* y
            EOS.f_total(t,m+a,h-2a-b-c-l,p+b-l,he-f,i+f-g,j+g;
                        nHm=hm+c,nH2p=mp+l,nD=D,nDp=dp,nHD=hd,coulomb,hs)/(n*K_BOLTZ*t)
        end
        ForwardDiff.gradient(potential,zero(SVector{6,typeof(t)}))
    end
    # Subtraction of logarithms and reference energies gives absolute
    # roundoff on their scale, especially in the cold ionization rows.
    tol=256eps()*max(1.,maximum(abs,reference(T)))
    for (a,b) in zip(affinities(T),reference(T))
        @test isapprox(a,b;atol=tol,rtol=0.)
    end
    A=ForwardDiff.derivative(u->affinities(T*exp(u)),0.)
    B=ForwardDiff.derivative(u->reference(T*exp(u)),0.)
    for (a,b) in zip(A,B)
        @test isapprox(a,b;atol=tol,rtol=256eps())
    end
    @test_throws ArgumentError Net.helmholtz_constants(T,d,e,-mp)
    @test_throws ArgumentError Net.helmholtz_constants(T,d,-e,mp)
    @test_throws ArgumentError Net.helmholtz_constants(T,d,e,mp;log_partition=NaN)
end

@testset "Thermal ion affinities and their temperature response" begin
    # Hirata & Padmanabhan (2006), eq. 15. The factor four counts
    # H(1s) and free-electron spin relative to the singlet. The EOS
    # keeps the finite electron mass in the heavy translation ratio.
    T=1000.
    d=(nH2=0.,nH=1.,nHp=1e-6,nHe=0.,nHep=0.,nHepp=0.,nD=0.,nDp=0.,nHD=0.)
    a=Net.helmholtz_constants(T,d,1e-6,0.;coulomb=false,hs=false)
    le=(H_PLANCK^2/(2π*M_E*K_BOLTZ*T))^1.5
    factor=le*exp(a.lnK_Hm + CHI_HM_ERG/(K_BOLTZ*T))
    # The dilute electron EOS retains relativistic translation. Expand
    # the Boltzmann integral of p² dp through θ² (θ³ < 5e-21 here).
    θ=K_BOLTZ*T/(M_E*C_LIGHT^2)
    translation=1+15θ/8+105θ^2/128
    @test isapprox(factor,4*(M_H/(M_H+M_E))^1.5*translation;rtol=128eps())
    for (t,n) in ((1000.,1.),(7000.,1.e15),(51000.,4.e22))
        for (D,mp) in ((0.,0.03),(2.5e-5,0.03),(2.5e-5,0.1))
            check(t,n,D,mp)
        end
    end
    for coulomb in (false,true), hs in (false,true)
        check(42000.,3.e22,2.5e-5,0.05;coulomb,hs)
    end
end

end
