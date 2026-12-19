using Titan
using Titan.ModelAtom: build_he1, build_cr_atom, solve_atom_qss, RY_ERG
using Titan.Constants: DEFAULT_MG6_EDGES_EV, H_PLANCK

function compare()
    println("nmax,rule,T,ne,alpha,reference,fraction")
    dark=zeros(6)
    for nmax in (5,6,8,12,16,24,40)
        a = build_he1(;nmax)
        for rule in (:native,:plain)
            # Only the old-rule control replaces the resolved high shells.
            # The runtime cross section is always evaluated first.
            if rule==:plain
                for i in eachindex(a.levels)
                    startswith(a.levels[i].label,"n=") || continue
                    n=sqrt(RY_ERG/a.levels[i].χ)
                    νt = a.levels[i].χ / H_PLANCK
                    a.σ[i] = ν -> ν < νt ? 0.0 : 7.906e-18 * n * (νt / ν)^3
                end
            end
            B = build_cr_atom(a,6,collect(DEFAULT_MG6_EDGES_EV))
            for T in (3.,54.5,100.,200.,1e3,1e4,3e4,1e5,1e6)
                vf=3.294e-11/(sqrt(T/15.54)*(1+sqrt(T/15.54))^0.309*(1+sqrt(T/3.676e7))^1.691)
                for ne in (1.e-8,100.)
                    s=solve_atom_qss(B,T,ne,0.,1.,dark,dark,ones(6);N_col=0.)
                    isfinite(s.α_tot) || error("Invalid capture for $nmax $rule $ne $T")
                    println(join((nmax,rule,T,ne,s.α_tot,vf,s.α_tot/vf-1),","))
                end
            end
        end
    end
end
compare()
