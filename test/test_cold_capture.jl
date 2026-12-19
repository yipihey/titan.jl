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

# The first Rydberg bin and second photon group put the old inverse
# factor exp(χ_n/kT) outside Float64 at low T. Use the same photon
# nodes in BigFloat with the two original exponentials kept separate.
const MA = Titan.ModelAtom
function inverse_reference(cr,T,moment)
    sh = first(cr.rec_tail)
    χ = BigFloat(sh.χ)
    kT = BigFloat(T)*K_BOLTZ
    lo,hi = BigFloat.(cr.tail_edges_erg[1:2])
    @assert χ < lo
    wlo = lo/χ-1
    scale = kT/(kT+χ)
    xmax = (hi-lo)/(hi-lo+χ*scale)
    integral = sum(eachindex(MA._GL8_X)) do i
        x = xmax*MA._GL8_X[i]
        w = wlo+scale*x/(1-x)
        E = χ*(1+w)
        jac = scale/((1-x)^2*(1+w))
        gf = MA._gaunt_bf_seaton(sh.n_eff,sh.Z_eff,E/H_PLANCK)
        occupation = exp((lo-χ*w)/kT)/(-expm1(-E/kT))
        MA._GL8_W[i]*xmax*gf*jac*occupation*E^moment
    end
    integral*exp(-cr.χ[first(cr.top_indices)]/kT)
end

function inverse_moment(cr,T,moment)
    ws = MA._atom_ws(typeof(T),cr.N,cr.ng)
    block = MA._t_block(ws,cr,T)
    # Six entries per shell and group. Inverse number and energy
    # moments are entries 3 and 6, respectively.
    block.tl[6+3*(moment+1)]*MA._tail_inverse_factor(cr,first(cr.top_indices),T)
end

@testset "Cold Rydberg inverse and He shell consistency" begin
    edges = collect(DEFAULT_MG6_EDGES_EV)
    dark = zeros(6)
    for nmax in (5,6,8)
        he = MA.build_cr_atom(MA.build_he1(;nmax),6,edges)
        result = solve_atom_qss(he,3.,1.e-8,0.,1.,dark,dark,ones(6))
        @test isfinite(result.α_tot) && result.α_tot>0
        @test all(isfinite,result.n_lev)
    end
    # At T=2 K the first He II tail binding exceeds 709 kT,
    # while the difference from the top binding is representable.
    _,he1,he2 = get_cr_atoms(6,edges)
    @test first(he2.rec_tail).χ/(K_BOLTZ*2)>log(floatmax(Float64))
    for cr in (he1,he2), T in (2.,3.,29.999,30.,30.001,100.,1.e4), m in 0:1
        value = inverse_reference(cr,T,m)
        @test isfinite(value) && value>0
        @test isapprox(inverse_moment(cr,T,m),value;rtol=1.e-8)
        # Dimensionless log derivative by a centred difference with
        # a small fractional step in extended precision.
        h = big"1e-10"
        target = (inverse_reference(cr,T*(1+h),m)-inverse_reference(cr,T*(1-h),m))/(2h*value)
        slope = T*ForwardDiff.derivative(t->inverse_moment(cr,t,m),T)/value
        @test isapprox(slope,target;atol=1.e-6,rtol=1.e-6)
    end
end
end
