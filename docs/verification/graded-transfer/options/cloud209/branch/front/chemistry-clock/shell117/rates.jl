# Decompose actual rate evaluations at both implicit stages.
include(abspath("scripts/graded_front.jl"))
module Neutral
include(abspath("scripts/graded_exchange.jl"))
end

function measure(st,old,cfg,bc,L,dt,theta,k)
    sink = _line_snapshot(st,old,cfg,bc,L,dt,theta,nothing)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    shell = only(tracer_terms(w,st,L,sink[:residual],k:k,I_H2))
    evalstate = (;r=w.rθ,rho=w.dθ,T=w.Tθ,x_chem=w.xθ,Y_nuc=w.Yθ)
    (;d,h,eq) = Neutral.neutral_inputs(evalstate,cfg,k)
    cycle = Neutral.neutral_cycle(evalstate,cfg,k)
    rates = sink[:h2_sources][k]
    @assert isapprox(rates.hd,-cycle.fr-cycle.nx;rtol=64eps(Float64))
    factor = 2*w.dmθ[k]/d.nH_tot
    forward = h.R_3b_neu*h.nH_mol^2
    reverse = h.R_3b_neu*Neutral.P._xexp(eq.lnK_H2,d.nH2)
    @assert isapprox(rates.neutral,h.R_H2_3b_neu;atol=64eps(max(forward,reverse)),rtol=0.)
    @assert isapprox(shell.chem,factor*sum(rates);atol=64eps(factor*sum(abs,rates)),rtol=0.)
    (;shell...,T=w.Tθ[k],rho=w.dθ[k],x=w.xθ[I_H2,k],forward=factor*forward,
     reverse=factor*reverse,map(r->r*factor,rates)...,
     hd_neutral=-factor*cycle.nx,hd_charged=-factor*cycle.fr,hd3=factor*cycle.hd3,
     Q=cycle.q,Q_three=cycle.q3*cycle.guard,Q_exchange=cycle.qex)
end

function run(lit,root,out,step,k)
    function observe(before,stage,st,cfg,bc,L,info,lines,res,ledger)
        @assert cfg.mesh.mode===:eulerian && st.r==before.r && cfg.convection.enabled
        dt = info.dt_used
        old = build_old_stage(before,cfg)
        bdf = combine_bdf2_old(before,stage,cfg;bc,old_n=old)
        a = measure(stage,old,cfg,bc,L,GAMMA*dt,0.5,k)
        b = measure(st,bdf,cfg,bc,L,C2*dt,1.,k)
        for (phase,row) in (("TR",a),("BDF",b))
            Experiment.append_row(joinpath(out,"rates.csv"),(;step,k,info.bins,info.bin,dt,phase,row...))
        end
        integral(f) = dt*(GAMMA*(1+B_BDF)*getproperty(a,f)+C2*getproperty(b,f))
        x0,x1 = before.x_chem[I_H2,k],st.x_chem[I_H2,k]
        keys = (:forward,:reverse,:neutral,:electron,:hm,:ion,:lw,:hd,:hd_neutral,:hd_charged,:hd3,:mix,:chem,:residual)
        terms = NamedTuple{keys}(map(f->integral(f)/b.g,keys))
        adv = (integral(:adv)-x0*integral(:dm))/b.g
        closure = (x1-x0)-(adv+terms.mix+terms.chem)
        Experiment.append_row(joinpath(out,"fraction.csv"),(;step,k,info.bins,info.bin,dt,
            x0,x1,adv,terms...,closure,T=st.T[k]))
    end
    refine_cloud_step(replay_tables(lit,root),root,out,step,[1,2,4];observe)
end
run(ARGS[1:3]...,parse.(Int,ARGS[4:5])...)
