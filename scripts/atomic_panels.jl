# Compare threshold quadrature on the same H atom and radiation bands.
# Sum the spontaneous Milne coefficients directly, before any cascade.
using Titan
using Titan.Constants
using Titan.ModelAtom: build_hydrogenic_lres, _build_bf_panels_for_level, _BF_OFFSET_EV
using Titan.Config: DEFAULT_MG6_EDGES_EV

function panels(atom,offsets)
    edges = collect(DEFAULT_MG6_EDGES_EV)
    lo,hi = [0.;edges],[edges;Inf]
    [_build_bf_panels_for_level(atom.σ[i],a.χ,length(lo),lo,hi,offsets)
        for (i,a) in enumerate(atom.levels)]
end

function capture(atom,grid,T)
    pref = (H_PLANCK^2/(2π*M_E*K_BOLTZ*T) * M_H/M_P)^1.5/(2atom.gplus)
    ground = number = energy = slope = 0.
    for (level,ps) in zip(atom.levels,grid)
        for p in ps, j in eachindex(p.hν)
            x = (p.hν[j]-level.χ)/(K_BOLTZ*T)
            f = pref*level.g*p.w4πσ_hν[j]*p.Bpref[j]*exp(-x)
            level.E==0 && (ground+=f)
            number += f
            energy += f*p.hν[j]
            slope += f*(x-1.5)
        end
    end
    (;ground,number,energy,slope)
end

function audit()
    a = build_hydrogenic_lres(1;n_lres=5,nmax=16,coll=:chianti)
    old = [0.,0.02,0.25,3.,35.,400.,3000.]
    println("rule,nodes,T,ground,number,energy,slope")
    temps = sort!(unique!([2.4338159499855037,3.55438165768802,17.633793117391896,
                           54.5,178.4868289930695,10.0 .^ (0:0.125:6)...]))
    for (label,offsets) in (("old",old),("active",collect(_BF_OFFSET_EV)),
            (("ratio$r",1e-4 .* r .^ (0:floor(Int,log(r,5000/1e-4)))) for r in (5.,4.,3.,2.,1.5,1.25))...)
        grid = panels(a,offsets)
        nodes = sum(length(p.hν) for ps in grid for p in ps)
        for T in temps
            row = capture(a,grid,T)
            println(join((label,nodes,T,values(row)...),","))
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && audit()
