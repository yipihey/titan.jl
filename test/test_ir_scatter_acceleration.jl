using Test, ForwardDiff
using ForwardDiff: value
import Titan.TimeRays as Rays
include("../scripts/ir_scatter_acceleration.jl")

@testset "Isotropic source predictor" begin
    g=Rays.disk([0.,0.125,0.5,1.,10.])
    old=Rays.isotropic(g,zeros(4))
    solved=Rays.isotropic(g,zeros(4))
    chi=[0.,0.25,2.,30.]
    q=[3.,-1.,2.,-0.25]
    # Compare to a full angular solve of a perturbation switched on
    # over half the interval. Use both signs and test the Jacobian.
    for h in (1e-7,0.125,2.,128.,1e8)
        response(x)=scatter_response!(similar(x,4),g,view(x,1:4),h,view(x,5:8))
        x=vcat(chi,q)
        Rays.advance!(solved,old,g,chi,q,h/2,0.)
        @test response(x)≈solved.energy rtol=32eps()
        J=ForwardDiff.jacobian(response,x)
        @test J[:,5:end]*q≈solved.energy rtol=64eps()
        # The centred log-opacity difference has a second order error.
        dx=cbrt(eps())
        direction=vcat(chi,zeros(4))
        finite=(response(x+dx*direction)-response(x-dx*direction))/(2dx)
        @test maximum(abs,J*direction-finite)<=64dx^2*maximum(abs,solved.energy)
    end
    @test scatter_defect([1.,-2.],[0.,0.25],4.,1.,[0.,3.])==0.5
    @test_throws ErrorException scatter_defect([1.],[1.],1.,1.,[-1.])
    # An unconverged inner iteration may only return a plain update.
    out=(;energy=ones(4),average=ones(4))
    u,n=scatter_prediction(g,chi,1.,1.,ones(4),zeros(4),out,eps(),1)
    @test u==out.average && n==1
    @test u!==out.average
end
