# Replay the rate products with the original level populations and
# thermal factors. Check the ordinary calculation for each atom first.
using Titan.Constants: K_BOLTZ, EV_ERG, A_RAD
using Titan.EnergyLedger: _Wide

function atomic_products(x,r,g,mean,energy;out=nothing)
    kt=K_BOLTZ*x.T
    invT=inv(kt)
    invroot=inv(sqrt(x.T))
    corrected=0.
    for (i,sol) in enumerate((r.H,r.He1,r.He2))
        atom=r.models[i]
        col=(x.N_col_H,x.N_col_He1,x.N_col_He2)[i]
        scale=x.nc*(i==1 ? x.α3_H : x.α3_He)
        lo=atom.lo_ev[g]*EV_ERG
        bs=Atoms.planck_frac_scaled(lo/kt,atom.hi_ev[g]*EV_ERG/kt)
        norm=inv(A_RAD*x.T^4*bs)
        rg=mean*norm
        total=wide=0.
        for (photons,lines) in enumerate((atom.lines,atom.twoph)), l in lines
            single=photons==1
            (single ? l.g_line : l.g_mid)==g || continue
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
            full=compensated(energy)
            wide+=full
            out===nothing && continue
            alt=power(true)
            Experiment.append_row(out,(;x.theta,x.band,atom=i,photons,l.u,l.l,
                upper_n=atom.shell_n[l.u],lower_n=atom.shell_n[l.l],ev=l.ΔE/EV_ERG,
                pref,nu,nl,l.g_ratio,w,a.occupation,a.net,alternate=alt.net,
                norm,a.boltz,a.om,rounded=compensated(_Wide(mean)),full))
        end
        @assert total==sol.Λ_bb_g[g]
        corrected+=wide
    end
    corrected
end
