# Isolate rate arithmetic from the equilibrium model, EOS and time integration.
include("graded_exchange.jl")

function roundoff_probe(st,cfg,k)
    (;T,d,ne,eq,h) = neutral_inputs(st,cfg,k)
    a,b,l = h.nH_mol,d.nH2,eq.lnK_H2
    K = exp(l)
    _,_,_,ke = P.h2_kdiss_analytic(T,d.nH,d.nH2,d.nHe,ne)
    scale = 2/d.nH_tot
    u,v = h.R_3b_neu,ne*ke
    # Offline test only for finite ordinary cloud inputs. Retain the
    # product error in a² and use the same departure in both reactions.
    all(x->floatmin(Float64)<=x<Inf,(a,b,K,a*a,K*b,u,v)) || error("Expected normal inputs")
    aa = a*a
    diff = fma(-K,b,aa)+fma(a,a,-aa)
    shared = u*diff+v*(diff/K)
    # Only replace the exp and downstream arithmetic. Do not recompute
    # lnK, the collider factors, or the smoothed density at higher precision.
    function exact(logK)
        kb = exp(BigFloat(logK))
        (BigFloat(a)^2-kb*b)*(BigFloat(u)+BigFloat(v)/kb)
    end
    base = exact(l)
    par = R.eos_parameters(cfg.microphysics)
    wide = P.equilibrium_constants(BigFloat(T),BigFloat(d.nH2),BigFloat(d.nH),BigFloat(d.nHp),
             BigFloat(d.nHe),BigFloat(d.nHep),BigFloat(d.nHepp),BigFloat(ne);par).lnK_H2
    (;step=st.step,k,T,a,b,l,K,u,v,scale,neutral=h.R_H2_3b_neu,electron=h.R_H2_e,
      original_s=scale*h.R_H2_3b,shared_s=scale*shared,
      err_s=Float64(scale*(h.R_H2_3b-base)),shared_err_s=Float64(scale*(shared-base)),
      log_diff=Float64(wide-l),wide_shift_s=Float64(scale*(exact(wide)-base)),
      log_ulp_s=Float64(scale*(exact(nextfloat(l))-base)))
end

function measure_roundoff(lit,root,out,steps...)
    replay_tables(lit,root)
    latest,cfg,_ = Experiment.restore(root;exact_runtime=true)
    !ispath(out) && cfg.microphysics.include_deuterium || error("Need new file and deuterium")
    setprecision(BigFloat,256) do
        for step in parse.(Int,steps)
            path = joinpath(root,"ck",@sprintf("ck_%09d.h5",step))
            hash = Experiment.digest(path)
            st,c = load_checkpoint(path)
            cfg==c && st.step==step<=latest.step || error("Wrong state")
            for k in 12:19
                vals = roundoff_probe(st,cfg,k)
                all(isfinite,values(vals)) || error("Nonfinite rate")
                Experiment.append_row(out,(;vals...,hash))
            end
            hash==Experiment.digest(path) || error("Input changed")
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && measure_roundoff(ARGS...)
