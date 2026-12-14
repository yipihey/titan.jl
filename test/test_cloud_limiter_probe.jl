# Use a dedicated single-threaded process, never a simulation session.
include(joinpath(@__DIR__,"..","scripts","cloud_limiter_probe.jl"))

@testset "Stationary extension of a harmonic slope" begin
    for s in (-1.,1.), ratio in (1.e-12,0.125,1.,8.,1.e12), a in (1/3,1/2,2/3)
        p=[s,ratio*s,a]
        exact(v)=v[1]*v[2]/(v[3]*v[2]+(1-v[3])*v[1])
        extension(v)=stationary(v...,p...,exact(p))
        @test extension(p)==exact(p)
        # Compare on the scale of the whole gradient. Differentiating the
        # quotient can cancel one component for very unequal slopes.
        @test ForwardDiff.gradient(exact,p) ≈ ForwardDiff.gradient(extension,p) rtol=32eps()
        @test isfinite(extension([1.,-1.,0.5]))
    end
    for (x,y) in ((-1.,1.),(1.,-1.),(0.,0.),(-1.,0.),(0.,1.))
        @test stationary(1.,1.,0.5,x,y,0.5,0.)==0.
    end
end
