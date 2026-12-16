# Offline first-line-pass experiment. Try an alternative proposal only
# after the ordinary full correction fails to reduce the merit.
include("ion_search.jl")

function retry_helium(old,dt,trial,merit)
    (;m,t,a,u)=trial
    y=copy(t.y)
    changed=false
    for k in eachindex(y)
        # With nonnegative history, fixed production and fixed loss per
        # ion, the entire left-hand side scales with the He++ density.
        # Recompute all coefficients and residuals before testing descent.
        history=a[k].history[10]
        history>=0 || continue
        r=t.states[k]
        prod,loss=r.gross.He2
        lhs=r.d.nHepp/dt+loss
        rhs=prod+history/dt
        0<lhs<Inf && 0<rhs<Inf || continue
        abs(Moving.TR.helium_direction(r,history,dt).raw[10])>=merit || continue
        value=y[k][10]*(rhs/lhs)
        0<value<Inf || return nothing
        y[k]=setindex(y[k],value,10)
        changed=true
    end
    changed || return nothing
    evaluate()=Transport.evaluate(m,old,dt,a,y;ir_lo=t.ir_lo)
    fresh=Moving.kinetic_proposal(evaluate)
    isnothing(fresh) ? nothing : Moving.assemble(m,old,dt,u,a,fresh)
end

function revised(base,old,dt)
    tol=1e-8
    converged(s)=s.force<=tol && Transport.accepted(s.t,s.a,tol,0.) && Moving.inventory_error(s.t)<=64eps()
    s=Moving.initial_trial(base,old,dt,old)
    probes=retries=used=0
    for iter in 0:64
        converged(s) && return (;s,iter,probes,retries,used)
        iter==64 && break
        A,b=Moving.tangent(base,old,dt,s)
        change=reshape(A\b,Moving.B,:)
        factor=1.
        while true
            @assert factor>0
            probes+=1
            trial=Moving.proposal(base,old,dt,s,change,factor,true,tol,converged)
            if !isnothing(trial)
                if trial.merit<s.merit || converged(trial)
                    s=trial
                    break
                end
                if factor==1.
                    next=retry_helium(old,dt,trial,s.merit)
                    if !isnothing(next)
                        retries+=1
                        if next.merit<s.merit || converged(next)
                            used+=1
                            s=next
                            break
                        end
                    end
                end
            end
            factor/=2
        end
    end
    error("No convergence in the helium proposal trial")
end

function compare_helium(base,old,dt,folder,label,j,trace,out)
    a=probe_search(base,old,dt,folder,label,j,trace)
    a.rejected==0 && return
    b=revised(base,old,dt)
    x=a.s.t.states
    y=b.s.t.states
    temp=maximum(abs(p.T-q.T) for (p,q) in zip(x,y))
    pressure=maximum(abs(p.pressure/q.pressure-1) for (p,q) in zip(x,y))
    h2=maximum(abs(2*(p.d.nH2/p.d.nH_tot-q.d.nH2/q.d.nH_tot)) for (p,q) in zip(x,y))
    group=maximum(maximum(abs.(p.E./q.E.-1)) for (p,q) in zip(x,y))
    velocity=maximum(abs.(a.s.u.-b.s.u))
    Experiment.append_row(out,(;label,j,dt,ordinary=a.iter,revised=b.iter,b.probes,b.retries,b.used,
        score=b.s.score,inventory=Moving.inventory_error(b.s.t),temp,pressure,h2,group,velocity))
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==8 || error("Expected SOURCE BOUNDARY TABLES CONTROL FLASH MESH NEW_TRACE NEW_COMPARISON")
    ispath(ARGS[end]) && error("Choose a fresh comparison file")
    search_history(ARGS[1:end-1]...;visit=(args...)->compare_helium(args...,ARGS[end]))
end
