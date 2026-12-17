include("trial_exchange.jl")
using Titan, Test, ForwardDiff
using Titan.Constants: C_LIGHT
const integrated=first(ARGS)=="--integrated"
integrated && popfirst!(ARGS)
const exchange=integrated ? Titan.Residuals._continuum_exchange : ExchangeTrial.exchange

function evaluate(file)
    lines=readlines(file)
    header=first(lines)
    @assert split(header,",")[13:17]==["energy","prior","mean","opacity","emiss"]
    count=0
    worst=0.
    relative=0.
    for line in Iterators.drop(lines,1)
        r=parse.(Float64,split(line,","))
        E,old,mean,k,eta=r[13:17]
        θ=r[7]
        @assert mean==θ*E+(1-θ)*old
        exact=C_LIGHT*BigFloat(k)*(θ*BigFloat(E)+(1-θ)*BigFloat(old))-eta
        y=exchange(k,mean,eta,E,old,θ)
        scale=r[6]*r[8]/r[10]*1e6
        worst=max(worst,Float64(abs(y-exact)*scale))
        gross=abs(eta)+abs(C_LIGHT*k*mean)
        # The leading fused difference and final addition each round
        # once at the net scale. The low products round at the scale
        # of an input spacing, with one omitted low × low product.
        @test abs(y-exact)<=2eps(1.)*abs(exact)+4eps(1.)^2*gross
        if gross>0
            relative=max(relative,Float64(abs(y-exact)/gross))
        end
        count+=1
    end
    @test count>0 && count%6==0
    # Compare to the unrounded exchange in units of the existing gas check.
    println((;count,worst,relative))
end

@testset "Thermal exchange" begin
    for θ in (0.5,1.)
        old=3.25
        x=[0.75,4.,C_LIGHT*3.]
        mean(v)=θ*v[2]+(1-θ)*old
        precise(v)=exchange(v[1],mean(v),v[3],v[2],old,θ)
        original(v)=C_LIGHT*v[1]*mean(v)-v[3]
        @test ForwardDiff.gradient(precise,x)==ForwardDiff.gradient(original,x)
        @test precise(x)==original(x)
        @test exchange(0.,mean(x),1.,x[2],old,θ)==-1.
    end
    @test exchange(1.,1.,C_LIGHT,nextfloat(1.),1.,0.5)==C_LIGHT*eps(1.)/2
    if !integrated
        @test_throws ErrorException exchange(1.,1.,1.,1.,1.,0.25)
    end
    evaluate(only(ARGS))
end
