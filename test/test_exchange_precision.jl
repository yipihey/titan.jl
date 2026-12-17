module TestExchangePrecision
using Test, ForwardDiff
using Titan.Constants: C_LIGHT
using Titan.Residuals: _continuum_exchange

@testset "Absorption near emission balance" begin
    # A one-spacing change disappears from the rounded trapezoid.
    @test _continuum_exchange(1.,1.,C_LIGHT,nextfloat(1.),1.,0.5)==C_LIGHT*eps(1.)/2
    old = 38.77029544787938
    for θ in (0.5, 1.0, 0.75, 0.6), n in -2:2
        E = nextfloat(59.663040128502985,n)
        κ = 1.7774168072227417e6
        mean(e) = θ*e + (1.0-θ)*old
        η = (C_LIGHT*κ)*mean(E)
        exact = C_LIGHT*BigFloat(κ)*(θ*BigFloat(E)+(1-θ)*BigFloat(old))-η
        corrected(x) = _continuum_exchange(x[1],mean(x[2]),x[3],x[2],old,θ)
        direct(x) = C_LIGHT*x[1]*mean(x[2])-x[3]
        x = [κ,E,η]
        # First-order rounding at the scale of the difference, plus
        # second-order terms from the product of the two low words.
        @test abs(corrected(x)-exact) <= 2eps(1.)*abs(exact)+8eps(1.)^2*η
        @test ForwardDiff.gradient(corrected,x)==ForwardDiff.gradient(direct,x)
        # Absorption uses the full weighted endpoints even when a
        # remainder by itself would disappear on addition to E.
        lo,prior_lo = eps(E)/4,-eps(old)/4
        tail = θ*lo + (1-θ)*prior_lo
        wide(x) = _continuum_exchange(x[1],mean(x[2]),x[3],x[2],old,θ,tail)
        reference = C_LIGHT*BigFloat(κ)*(θ*(BigFloat(E)+lo)+(1-θ)*(BigFloat(old)+prior_lo))-η
        @test abs(wide(x)-reference) <= 2eps(1.)*abs(reference)+8eps(1.)^2*η
        @test ForwardDiff.gradient(wide,x)==ForwardDiff.gradient(direct,x)
        @test _continuum_exchange(0.,mean(E),η,E,old,θ)==-η
    end
end
end
