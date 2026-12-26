module SphericalTransportTests
using Test
include(joinpath(@__DIR__,"..","scripts","spherical_transport.jl"))
using .SphericalTransport: run, exact

@testset "Exact moving contact in mass coordinates" begin
    m = [-1.,0.,0.5,2.]
    @test exact(m,0.25,1;contact=true) == [1 -1 1 0; 0.5 0 0.25 0.25; 1.5 1.5 0 1.5]
end

@testset "Conservative advection on spherical grids" begin
    for dir in (-1,1), courant in (0.25,0.125)
        for method in (:native,:limited), n in (1,2,4,8,16,32)
            s = run(:wind,n,dir,method;courant,contact=true)
            # Roundoff scale per integration step for this O(1) problem.
            @test max(s.defect,s.excess,s.closure) <= 16eps()*s.steps
        end
        for case in (:wind,:front), method in (:native,:volume,:mass,:limited)
            a,b = (run(case,n,dir,method;courant) for n in (16,32))
            @test max(b.defect,b.excess,b.closure) <= 16eps()*b.steps
            # Allow pre-asymptotic variation on the two finest meshes.
            order = method in (:mass,:limited) ? 3 : 2
            @test abs(log2(a.specific_energy/b.specific_energy)-order)<0.25
            @test abs(log2(a.fraction/b.fraction)-order)<0.25
        end
    end
    # Negative control. Bounded face values alone permit overshoots.
    @test run(:wind,4,-1,:mass;contact=true).excess>0.01
end
end
