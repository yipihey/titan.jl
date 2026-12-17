using Test, ForwardDiff
include("factored_isotope.jl")

@testset "Nuclear advection as a conservative perturbation" begin
    # Uniform composition must inherit exactly the continuity residual,
    # even when stored mass changes by a fraction of one ulp.
    y=0.7499620969156096
    m=8.808580885021785e36
    for mass in (m,prevfloat(m),nextfloat(m)), residual in (-1.,0.,1.)
        @test conservative_y(mass,y,y,1.,y,y,1e25,2e25,residual)==y*residual
        @test history_y(y,y,m,mass)==y
    end
    # With nonuniform composition test both the value and derivative
    # against the original conserved tracer equation in exact dyadics.
    function trial(x,new)
        m,y,h,lo,hi,inflow,outflow=x
        n,old=4.,0.25
        continuity=(m-n)/h+outflow-inflow
        new ? conservative_y(m,y,old,h,lo,hi,inflow,outflow,continuity) :
              (m*y-n*old)/h + (outflow*hi-inflow*lo)
    end
    x=[8.,0.5,2.,0.125,0.75,-0.25,-0.5]
    @test trial(x,true)==trial(x,false)
    @test ForwardDiff.gradient(x->trial(x,true),x)==ForwardDiff.gradient(x->trial(x,false),x)
    mg,mn,yg,yn=2.,1.,0.5,0.125
    ms=mg+B_BDF*(mg-mn)
    exact=(big(mg)*yg+big(B_BDF)*(big(mg)*yg-big(mn)*yn))/(big(mg)+big(B_BDF)*(mg-mn))
    @test abs(history_y(yg,yn,mn,ms)-exact)<=eps(Float64(exact))
end
