# Single-threaded hydrogen atom checks. Compare separate Julia processes
# at the same optimization level. Warm the solver and table before timing.
using Titan, Statistics
using Titan.Constants: DEFAULT_MG6_EDGES_EV
using Titan.ModelAtom: get_cr_atoms, solve_atom_qss

function benchmark()
    H = first(get_cr_atoms(6,collect(DEFAULT_MG6_EDGES_EV)))
    dark = zeros(6)
    # inv_norm_g only multiplies the energy absorption coefficients.
    # With no incident radiation those coefficients are not sampled here.
    factor = ones(6)
    solve(T) = solve_atom_qss(H,T,1.e-3,0.,1.e-3,dark,dark,factor)
    println("T,alpha,excited,ground")
    for T in (2.4338159499855037,3.,3.55438165768802,5.,10.,17.633793117391896,
              20.,29.999,30.,30.001,54.5,100.,178.4868289930695,1.e3,1.e4,1.e5,1.e6)
        a = solve(T)
        println(join((T,a.α_tot,a.α_B,a.α_tot-a.α_B),","))
    end
    batch(t,n) = sum(i->solve(t*(1+i*1.e-6)).α_tot,1:n)
    for t in (3.,54.5,200.,1.e4)
        batch(t,100)
        GC.gc()
        n = 2000
        sets = [@timed(batch(t,n)) for _ in 1:7]
        println(stderr,(;T=t,μs=median([r.time for r in sets])*1.e6/n,
                        bytes=median([r.bytes for r in sets])/n,atom_bytes=Base.summarysize(H)))
    end
end

benchmark()
