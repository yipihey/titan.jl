using Test
using Titan.MultigroupRad: flux_tie_weight
include("ir_static_closure.jl")

function sphere(cfg,depth,contrast,p)
    n=8
    rad=cfg.radiation
    weight=flux_tie_weight(depth/n,rad.flux_tie_lo,rad.flux_tie_hi)
    medium=[(;r=i/n,chi=depth,km=depth,rho=1.,q=depth*contrast,bath=1.,weight) for i in 1:n]
    geometry(medium,1,p,cfg)
end

cfg=Titan.load_config(only(ARGS))
methods=(:direct,:control,:joint)
@testset "Isotropic radiation through thin, blended and opaque shells" begin
    for depth in (.5,4.,20.), method in methods
        z=stationary(sphere(cfg,depth,0.,2),method)
        @test all(iszero,z.x)
        @test all(isone,z.E)
        @test iszero(z.budget)
        @test iszero(z.residual)
    end
end

@testset "Uniform sphere under illumination, both signs of the net luminosity" begin
    depth=.5
    for contrast in (-.25,1.), method in methods
        x=2depth
        expected=contrast*(1-2*(1-(1+x)*exp(-x))/x^2)/4
        gap=Inf
        for p in (1,4,16)
            z=stationary(sphere(cfg,depth,contrast,p),method)
            @test sign(z.x[end])==sign(contrast)
            @test all(e->sign(e-1)==sign(contrast),z.E)
            @test abs(z.x[end]-expected)<gap
            gap=abs(z.x[end]-expected)
        end
    end
end
