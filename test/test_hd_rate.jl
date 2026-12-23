using Test
using ForwardDiff
using Titan.PrimordialNet: hd_k50, hd_k51, hd_k54, HD_K54_JOIN_K

@testset "Ground-state deuterium charge transfer" begin
    # Savin (2002), DOI 10.1086/324218, Table 1, present results.
    # Eq. 6 fits the two directions independently. Include half a
    # printed unit in addition to the stated 6% and 4% fit errors.
    for (T,f,r,unit) in ((200.,1.40e-9,1.73e-9,1e-11),
                          (1000.,3.15e-9,3.29e-9,1e-11),
                          (2000.,4.23e-9,4.32e-9,1e-11),
                          (10000.,8.04e-9,8.07e-9,1e-11),
                          (25000.,1.14e-8,1.14e-8,1e-10),
                          (30000.,1.22e-8,1.23e-8,1e-10),
                          (35000.,1.30e-8,1.30e-8,1e-10))
        for (value,ref,err) in ((hd_k50(T),f,0.06),(hd_k51(T),r,0.04))
            @test (ref-unit/2)*(1-err) <= value <= (ref+unit/2)*(1+err)
        end
    end
end

@testset "Neutral HD formation across the temperature join" begin
    # Glover & Abel 2008, Table A1 reaction 37. Evaluate the printed
    # decimals at high precision with an explicit sum, independently
    # of the Float64 Horner implementation and its transition constant.
    setprecision(BigFloat,256) do
        c = parse.(BigFloat,split("-56.4737 5.88886 7.19692 2.25069 -2.16903 0.317887"))
        poly(x) = sum(c[i+1]*x^i for i in 0:5)
        low(t) = exp10(poly(log10(t)))
        high(t) = parse(BigFloat,"3.17e-10")*exp(-5207/t)
        left,right = BigFloat(1800),BigFloat(2000)
        @test low(left)<high(left) && low(right)>high(right)
        while Float64(left)!=Float64(right)
            mid = (left+right)/2
            if low(mid)>high(mid)
                right = mid
            else
                left = mid
            end
        end
        join = HD_K54_JOIN_K
        @test Float64(left)==join
        for t in (1000.,1800.,prevfloat(join),join,nextfloat(join),1900.,2000.,2001.,5000.)
            T = BigFloat(t)
            x = log10(T)
            k = t<=join ? low(T) : high(T)
            slope = t<=join ? sum(i*c[i+1]*x^(i-1) for i in 1:5) : 5207/T
            # Allow for cancellation in the decimal log polynomial and
            # its derivative. Scale by the sum of absolute term magnitudes.
            cond = sum(abs(c[i+1])*x^i for i in 0:5)
            rtol = 16eps(Float64)*log(10)*cond
            @test isapprox(hd_k54(t),k;rtol)
            @test isapprox(ForwardDiff.derivative(hd_k54,t),k*slope/T;rtol)
        end
    end
    # NIST 2004MIC/SU432-437:1 tabulates three significant figures
    # for the shock-tube fit. Half the last printed place is the limit.
    for (t,reported) in ((1900.,2.05),(1950.,2.19),(2000.,2.35),
                         (2050.,2.50),(2100.,2.66),(2112.,2.69))
        @test abs(hd_k54(t)*1e11-reported)<=0.005
    end
end
