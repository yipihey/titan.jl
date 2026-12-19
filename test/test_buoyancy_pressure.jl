module BuoyancyPressure
using Test, Titan, ForwardDiff
using Titan.Residuals: _radiation_moments, _tdc_face_geom_sup

@testset "Background radiation stress in buoyancy" begin
    E = [3. 2.; 1. 4.]
    f = [1/3 0.5; 1. 0.25]
    @test _radiation_moments(f,E,1) == (2.,4.)
    @test _radiation_moments(f,E,2) == (2.,6.)
    @test _radiation_moments(fill(1/3,1,1),fill(6.,1,1),1) == (2.,6.)
    @test _radiation_moments(zeros(0,1),zeros(0,1),1) == (0.,0.)
    stress(t) = first(_radiation_moments(f .+ t, E .* (1+t),1))
    @test ForwardDiff.derivative(stress,0.) == 6.

    cfg = Titan.Config.TitanConfig()
    function drive(a,b)
        _tdc_face_geom_sup(1.,0.5,1.,1.,1.,a,b,1.,1.,1.5,1.5,1.,1.,nothing,cfg,true)[end]
    end
    @test drive(2.,2.) == 0.
    @test drive(2.,3.) < 0 < drive(3.,2.)
    @test !isfinite(drive(-1.,-2.))
    @test !isfinite(drive(0.,2.))
end
end
