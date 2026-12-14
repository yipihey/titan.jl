# Run with --project=SOLVER. Both physical weight maps should be
# realizable by an independent curve of Newton displacements.
if !isdefined(@__MODULE__, :front_tangents)
    include("../scripts/front_tangents.jl")
end

@testset "D1 coordinates at the ionization front" begin
    @testset "Thermal stencil maps" begin
        for x in (0.,2. .^ (-54: -1)...), t in (-x,x)
            @test coordinates(t,:native) == t
            for (curve,target) in ((:exponential,exp(t)),(:rational,(1+t/2)/(1-t/2)))
                d=coordinates(t,curve)
                @test coordinates(-t,curve) == -d
                @test Titan.PrimordialNet._posmap(d) === Titan.Residuals.posmap(d)
                # Each ratio involves rounded additions, a division and
                # the inverse. Check that the round trip costs only a few ulps.
                @test abs(Titan.Residuals.posmap(d)-target) <= 4eps(target)
            end
        end
    end
    @testset "Fourth-order term in the production log weight" begin
        setprecision(BigFloat,256) do
            for h in (big(2.)^(-24),big(2.)^(-40)), t in (h,-h)
                p = log(Titan.Residuals.posmap(t))
                # The first neglected term after division by t^4 is O(t).
                measured = (p-t+7t^3/6)/(sign(t)*t^4)
                @test abs(measured-21//8) < 8h
            end
        end
    end
end
