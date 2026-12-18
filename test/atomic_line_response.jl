# Decompose the group 2 atomic emission using the same ordered Float64
# operations as the production solve. Keep material and all other bands fixed.
include("atomic_stage_inputs.jl")
using Titan.Constants: K_BOLTZ, EV_ERG, A_RAD
import ForwardDiff as FD

function split_lines(out,x,r,m)
    energy=_Wide(m.hi,m.lo)
    if m.theta==0.5
        energy=(energy+_Wide(m.prior,m.prior_lo))*0.5
    end
    kt=K_BOLTZ*x.T
    invT=inv(kt)
    invroot=inv(sqrt(x.T))
    for (i,sol) in enumerate((r.H,r.He1,r.He2))
        atom=r.models[i]
        col=(x.N_col_H,x.N_col_He1,x.N_col_He2)[i]
        scale=x.nc*(i==1 ? x.α3_H : x.α3_He)
        lo=atom.lo_ev[2]*EV_ERG
        bs=Atoms.planck_frac_scaled(lo/kt,atom.hi_ev[2]*EV_ERG/kt)
        norm=inv(A_RAD*x.T^4*bs)
        rg=x.E2*norm
        total=0.
        for (photons,lines) in enumerate((atom.lines,atom.twoph)), l in lines
            single=photons==1
            (single ? l.g_line : l.g_mid)==2 || continue
            w=Atoms._exp_neg_safe(scale*l.dv_ub)
            b=single && l.is_res && col>0 ? Atoms._voigt_beta(col*(l.sigma0_T1*invroot),l.av_T1*invroot) : 1.
            b>0 || continue
            pref=l.ΔE*(single ? b*l.Aul : l.A2)
            nu,nl=sol.n_lev[l.u],sol.n_lev[l.l]
            # Compare division in the cooling pass to multiplication by
            # the inverse thermal energy in the population equations.
            function power(reciprocal)
                over(z)=reciprocal ? z*invT : z/kt
                boltz=Atoms._exp_neg_safe(over(l.ΔE-photons*lo))
                if single
                    y=over(l.ΔE)
                    om=y>35 ? 1. : -expm1(-y)
                    occupation=rg*boltz/om
                    net=pref*(nu*(1+occupation)-nl*l.g_ratio*w*occupation)
                else
                    om=1.
                    occupation=l.g_ratio*w*(rg*rg)*boltz
                    net=pref*(nu-nl*occupation)
                end
                (;boltz,om,occupation,net)
            end
            a=power(false)
            alt=power(true)
            # Local experiment only. Retain the solver's opacities,
            # escape factors, Boltzmann factors and level populations.
            function compensated(E)
                rwide=E*norm
                if single
                    o=rwide*a.boltz/a.om
                    return Float64((nu*(1.0+o)-_Wide(nl)*l.g_ratio*w*o)*pref)
                end
                Float64((_Wide(nu)-_Wide(nl)*l.g_ratio*w*rwide*rwide*a.boltz)*pref)
            end
            total+=a.net
            Experiment.append_row(out,(;x.theta,x.band,atom=i,photons,l.u,l.l,
                upper_n=atom.shell_n[l.u],lower_n=atom.shell_n[l.l],ev=l.ΔE/EV_ERG,
                pref,nu,nl,l.g_ratio,w,a.occupation,a.net,alternate=alt.net,
                norm,a.boltz,a.om,rounded=compensated(_Wide(x.E2)),full=compensated(energy)))
        end
        @assert total==sol.Λ_bb_g[2]
    end
end

function measure(out,x,edges,m)
    E=[x.E1,x.E2,x.E3,x.E4,x.E5,x.E6]
    r=atom_solution(x,E,edges)
    value(s)=s.H.Λ_bb_g[2]+s.He1.Λ_bb_g[2]+s.He2.Λ_bb_g[2]
    @assert value(r)==x.line
    split_lines(joinpath(out,"lines.csv"),x,r,m)
    x.band==0 || return
    d=value(atom_solution(x,[FD.Dual(e,Float64(g==2)) for (g,e) in enumerate(E)],edges))
    @assert isfinite(d)
    function response(e)
        E[2]=e
        value(atom_solution(x,E,edges))
    end
    for j in -16:16
        energy=nextfloat(x.E2,j)
        Experiment.append_row(joinpath(out,"neighbors.csv"),(;x.theta,j,energy,line=response(energy)))
    end
    for p in 8:4:52
        h=ldexp(x.E2,-p)
        left,right=x.E2-h,x.E2+h
        low,high=response(left),response(right)
        Experiment.append_row(joinpath(out,"slopes.csv"),(;x.theta,p,left,right,low,high,
            slope=(high-low)/(right-left),primal=FD.value(d),derivative=FD.partials(d)[1]))
    end
end

function trace(input,detail,out)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    rows=filter(x->x.k==18,numeric_table(input))
    @assert [(x.theta,x.band) for x in rows]==[(a,b) for a in (.5,1.) for b in (0,2)]
    source=filter(m->m.k==18 && m.g==2,numeric_table(joinpath(detail,"material.csv")))
    mkdir(out)
    for x in rows
        m=only(r for r in source if r.theta==x.theta && r.band==x.band)
        @assert m.mean==x.E2 && m.line==x.line
        measure(out,x,Atoms._DEFAULT_CR_EDGES_MG6,m)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && trace(ARGS...)
