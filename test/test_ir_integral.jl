using Test, ForwardDiff
include("../scripts/ir_mixed_response.jl")
include("../scripts/ir_integral_row.jl")

@testset "Integral IR row and its local tangent" begin
    for tau in (0.,1e-12,prevfloat(0.5),0.5,1.,1e3,1e10,2.9627401158346105e13,1e17),
        forcing in (-2.,0.,1.), defect in (0.,1e-9)
        # Unit volume. An interval of 2 s represents an extrapolated
        # first-stage storage increment over the original one second.
        dr=0.25
        function row(x)
            integrated_ir_power(x,1.,tau,1.,2.,dr,defect,-forcing/2)
        end
        @test ForwardDiff.derivative(row,0.)==1.
        exact=setprecision(256) do
            t=BigFloat(tau)
            w=iszero(t) ? one(t) : -expm1(-t)/t
            (dr-BigFloat(defect)+w*forcing)/2
        end
        @test abs(-row(0.)-exact)<=8eps()*(abs(dr)+abs(forcing)+defect)
        for ds in (-1.,0.,0.5)
            direct=ir_difference_row(tau,0.,ds-dr+defect,forcing)
            w=first(ray_weights(tau))
            @test abs(2row(ds/2)-w*direct)<=16eps()*(abs(ds)+abs(dr)+abs(forcing)+defect)
        end
        # At large tau the derivative of absorbed energy approaches
        # zero while the derivative of the correction tends to -1/tau².
        f(t)=integrated_ir_power(0.,1.,t,1.,1.,0.,0.,1.)
        slope=setprecision(256) do
            t=BigFloat(tau)
            iszero(t) ? -one(t)/2 : ((t+1)*exp(-t)-1)/t^2
        end
        @test isapprox(ForwardDiff.derivative(f,tau),slope;rtol=32eps())
    end
end
