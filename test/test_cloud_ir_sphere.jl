using Test
include("../scripts/cloud_ir_sphere.jl")
@testset "Uniform static sphere, radial and oblique chords" begin
    r = [0.,1.,2.,3.,4.]
    for k in 1:4, μ in (0.,0.1,0.55,0.95,1.), chi in (0.,0.4,100.)
        R = k-0.5
        z = sqrt(16-R^2*(1-μ^2))
        beam(length) = 3+2exp(-chi*length)
        a,b = chord_pair(r,fill(chi,4),fill(3.,4),5.,k,μ)
        @test a ≈ beam(z-R*μ)
        @test b ≈ beam(z+R*μ)
    end
    c = angular(r,[0.1,0.,1.,10.],fill(6.,4),6.,2,16)
    @test c.energy ≈ 6.
    @test c.pressure ≈ 2.
    a,b = chord_pair(r,[1.,0.,0.,0.],[1.,0.,0.,0.],0.,3,1.)
    @test a == 0.
    @test b ≈ -expm1(-2.)
end
