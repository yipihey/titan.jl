module AngularLimits
using Test
include("../scripts/angular_limits.jl")

@testset "Open sphere isotropic pressure and dipole flux" begin
    for grid in ([0.,1.],[0.,0.5,1.],[0.,0.03,0.2,0.21,1.],collect(0:64)./64)
        a = angular_limits(grid)
        # Each cell contributes two half layers. Allow roundoff in
        # the path integral and the subsequent angular summation.
        tol = 16a.n*eps()
        @test a.max_f_error <= tol
        @test a.max_h_error <= tol
        @test abs(a.first_flux_ratio-1) <= tol
        @test abs(a.surface_ratio-1) <= tol
    end
end
end
