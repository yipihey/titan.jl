module ColdCaptureChecks
using Test, Titan, ForwardDiff
using Titan.ModelAtom: get_cr_atoms, solve_atom_qss, build_hydrogenic_lres
include(joinpath(@__DIR__,"..","scripts","atomic_panels.jl"))

@testset "Cold H bound-free quadrature" begin
    atom = build_hydrogenic_lres(1;n_lres=5,nmax=16,coll=:chianti)
    H = first(get_cr_atoms(6,collect(DEFAULT_MG6_EDGES_EV)))
    # A separate logarithmic refinement, starting at a quarter of the
    # first offset, controls the numerical error before taking a cascade.
    fine = panels(atom,2.5e-5 .* 1.5 .^ (0:47))
    dark = zeros(6)
    rate(T) = solve_atom_qss(H,T,1.e-3,0.,1.e-3,dark,dark,ones(6))
    ground(T) = (a=rate(T); a.α_tot-a.α_B)
    for T in (2.4338159499855037,3.,3.55438165768802,5.,10.,17.633793117391896,
              20.,29.999,30.,30.001,54.5,100.,178.4868289930695,1000.)
        ref = capture(atom,fine,T)
        active = capture(atom,H.bf_panels,T)
        # Resolve the integration at least two orders more tightly than
        # the percent-level uncertainty of total radiative capture.
        for k in (:number,:energy,:ground)
            @test isapprox(getproperty(active,k),getproperty(ref,k);rtol=1.e-4)
        end
        @test isapprox(active.slope,ref.slope;rtol=5.e-4)
        # Exercise the actual rate, including interpolation above 30 K.
        # Ground capture includes inverse collisional ionization, negligible
        # in this dilute limit. Differentiate with the solver's AD path.
        @test isapprox(ground(T),ref.ground;rtol=1.e-4)
        slope = T*ForwardDiff.derivative(ground,T)
        target = T*ForwardDiff.derivative(t->capture(atom,fine,t).ground,T)
        @test slope<0 && isapprox(slope,target;rtol=5.e-4)
        if T>=3
            # Verner & Ferland 1996, H I, reference fit begins at 3 K.
            x,y = sqrt(T/3.148),sqrt(T/7.036e5)
            reference = 7.982e-11/(x*(1+x)^0.252*(1+y)^1.748)
            @test isapprox(rate(T).α_tot,reference;rtol=0.03) # existing H Case A benchmark
        end
    end
end
end
