module OpaqueIR
using Test
include("../scripts/ir_opaque.jl")

@testset "Opaque transient IR flux equation" begin
    # Deep inside a uniform grey atmosphere the comoving flux of
    # uniform isotropic equilibrium radiation is zero, for either
    # velocity sign. The static sphere's quadratic source gives
    # F/(c E_bath) = 1/(3 χ R) at r = R/2.
    for n in (16,32,64,128)
        for depth in (1.,64.,1e10), velocity in (-1e5,1e5)
            @test iszero(opaque_probe(n,depth,velocity).response)
        end
    end
    for total in (1024.,1e10)
        errors = [abs(opaque_probe(n,total/n,0.).response-1) for n in (16,32,64,128)]
        @info "Diffusive flux at fixed total depth" total errors
        # A factor two per doubling demands at least first-order
        # accuracy before claiming convergence of this face value.
        @test all(errors[1:3] .> 2 .* errors[2:4])
    end
    # In transparent gas the incident lab bath instead imposes the
    # first-order velocity boost. A secant includes terms of order
    # (u/c)^2, so check the leading response to order |u|/c.
    for v in (-1e5,1e5)
        @test abs(opaque_probe(16,0.01,v).response+1) < abs(v)/C_LIGHT
    end
end
end
