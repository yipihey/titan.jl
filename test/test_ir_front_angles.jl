# A stationary emitting/absorbing sphere is a fixed point of every
# implicit time stage with the exact old history on each subannulus.
using Test
include("ir_front_angles.jl")

@testset "Impact subdivision in a uniform illuminated sphere" begin
    n=8
    r=collect(range(0.,1.,length=n+1))
    disk=Rays.disk(r)
    for contrast in (-0.5,0.,0.5)
        err=Inf
        for p in LEVELS
            old=zeros(length(disk.length)*p,4)
            static=sweep(r,old,ones(n),fill(contrast,n),1.,ones(n),Inf,p,nothing,true)
            # Static sweep records total means. The transient stage reads deviations.
            old[:,1:2].=static.next[:,1:2].-1
            exact=contrast*(1+3exp(-2))/2
            delta=abs(static.power[end]/pi-exact)
            @test contrast==0 ? delta<=64n*eps() : delta<err
            err=delta
            @test all(isapprox.(static.volume,disk.volume;rtol=16n*p*eps()))
            for h in (1e-4,1.,1e4)
                trial=sweep(r,old,ones(n),fill(contrast,n),1.,ones(n),h,p,zeros(n),true)
                # Each path contains at most 2n segments. Bound roundoff
                # on the bath scale, including summation over p annuli.
                @test maximum(abs,trial.next-old)<=64n*eps()
                @test maximum(abs,trial.power-static.power)/pi<=64n*p*eps()
            end
        end
    end
end
