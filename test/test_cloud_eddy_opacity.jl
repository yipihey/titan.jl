module CloudEddyOpacityChecks
using Test
include("../scripts/cloud_convection.jl")

@testset "Replay the solver's eddy opacity" begin
    rho = [2.,4.,6.]
    ell = [0.,5.,7.,0.]
    zone = Dict(:ell_if=>ell, :kap_tot=>[2.,6.,10.])
    face = Dict(:ell_if=>ell, :kap_if=>[0.,11.,13.,0.])
    @test eddy_optical_depth(zone,rho,2) == 4*3*5
    @test eddy_optical_depth(zone,rho,3) == 8*5*7
    @test eddy_optical_depth(face,rho,2) == 11*3*5
    @test eddy_optical_depth(face,rho,3) == 13*5*7
    @test_throws ErrorException eddy_optical_depth(merge(zone,face),rho,2)
    @test_throws ErrorException eddy_optical_depth(Dict(:ell_if=>ell),rho,2)
    face[:kap_if][2] = NaN
    @test_throws ErrorException eddy_optical_depth(face,rho,2)
end
end
