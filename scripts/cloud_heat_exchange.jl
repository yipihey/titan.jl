# Compare the thin limit of the TDC loss coefficient with the local
# temperature response of the radiation terms in the gas equation.
include("cloud_energy.jl")
include("verified_cloud.jl")
include("replay_tables.jl")
using Titan.TDC: AC_CGS
using Titan.MultigroupRad: planck_dB_group_fracs!

# Positive terms cool the gas. Copy before the next residual reuses w.
function heat_terms(w,s,k)
    (;emission=w.emiss[:,k],absorption=-C_LIGHT .* w.kap_E[:,k] .* s.E[:,k],
      lines=w.Λ_line[:,k] ./ s.rho[k])
end

function heat_columns(sample,T,h)
    0<h<1 && T>0 || throw(ArgumentError("Invalid temperature probe"))
    function column(lo,hi)
        # Divide both log derivatives by d(ac T⁴)/dlnT in the same units.
        rates = map((a,b)->(b.-a)./(8h*AC_CGS*T^4),lo.rates,hi.rates)
        (;rates,dp=hi.p-lo.p)
    end
    t = column(sample(1-h,1.),sample(1+h,1.))
    d = column(sample(1.,1-h),sample(1.,1+h))
    d.dp>0 || error("Nonpositive isothermal compressibility")
    delta = t.dp/d.dp
    (;delta,isochoric=t.rates,isobaric=map((a,b)->a.-delta.*b,t.rates,d.rates))
end

function exchange_probe(s,cfg,bc,L,k)
    scratch = copy(s)
    function sample(t,r)
        scratch.T[k] = s.T[k]*t
        scratch.rho[k] = s.rho[k]*r
        w = gas_endpoint(scratch,cfg,bc,L,k).w
        (;p=w.pθ[k],rates=heat_terms(w,scratch,k))
    end
    T = s.T[k]
    coarse = heat_columns(sample,T,2.0^-11)
    fine = heat_columns(sample,T,2.0^-12)
    # Rebuild the nominal workspace after all perturbations.
    w = gas_endpoint(s,cfg,bc,L,k).w
    dB = planck_dB_group_fracs!(zeros(L.ng),T,L.ng,cfg.radiation.edges_ev)
    chi = w.chi_m[:,k]
    ross = sum(dB)/sum(dB./chi)
    ross==w.kap_z[k] || error("Conduction or averaging changed the eddy opacity")
    total(x) = sum(x.emission)+sum(x.absorption)+sum(x.lines)
    change(x,y) = sum(sum(abs,b-a) for (a,b) in zip(x,y))
    v,p = fine.isochoric,fine.isobaric
    ell = w.ell_if[k+1]
    tau = ell*(s.rho[k]+s.rho[k+1])*(w.kap_z[k]+w.kap_z[k+1])/4
    row = (;step=s.step,zone=k,T,rho=s.rho[k],tau_outer=tau,eddy=w.kap_z[k],ross,
           ir_chi=chi[1],ir_scatter=w.sig_s_m[1,k],ir_absorb=w.kap_E[1,k],
           emission=sum(v.emission),absorption=sum(v.absorption),lines=sum(v.lines),
           continuum=sum(v.emission)+sum(v.absorption),net=total(v),
           change=change(coarse.isochoric,v),delta=fine.delta,
           continuum_p=sum(p.emission)+sum(p.absorption),lines_p=sum(p.lines),
           net_p=total(p),change_p=change(coarse.isobaric,p))
    all(isfinite,values(row)) || error("Nonfinite heat response at $(s.step) zone $k")
    row
end

function heat_history(tables,root,manifest,out,steps)
    verify_cloud_inputs(root,manifest,steps)
    replay_tables(tables,root)
    latest,cfg,bc = Experiment.restore(root)
    L = Experiment.check_layout(latest,cfg)
    L.ng>1 && uses_cia(cfg) && cfg.microphysics.include_deuterium ||
        error("Expected a multigroup cloud with CIA and deuterium")
    mkdir(out)
    for step in steps
        st,c = load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",step)))
        st.step==step && cfg==c && st.r==latest.r || error("Incompatible checkpoint")
        for k in 1:3
            Experiment.append_row(joinpath(out,"exchange.csv"),exchange_probe(st,cfg,bc,L,k))
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=5 || error("Expected TABLES ROOT MANIFEST NEW_DIR STEPS...")
    heat_history(ARGS[1:4]...,parse.(Int,ARGS[5:end]))
end
