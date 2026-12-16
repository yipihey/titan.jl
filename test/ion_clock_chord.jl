# Measured first-pass experiments only. No trial is used for evolution.
include("ion_clock_response.jl")
using LinearAlgebra: lu

# The tangent uses a logarithmic helium equation in place of row 10.
# Keep the preconditioner's original row scaling when changing the RHS.
function chord_factor(base,old,dt,s)
    A,b=Moving.tangent(base,old,dt,s)
    scale=vcat(s.t.scale,transpose(s.scale))
    scale[10,:].=1.
    @assert vec(Moving.balances(s,dt)./scale)==b
    (;factor=lu(A),scale)
end

function measured(case,reuse)
    (;base,old,dt)=case
    s=Moving.initial_trial(base,old,dt,old)
    cached=nothing
    builds=0
    tol=1.e-8
    for iter in 0:64
        if s.score<=tol && Moving.inventory_error(s.t)<=64eps()
            return (;s,iter,builds)
        end
        # Test holding the tangent only during the transport tail. A new
        # material or force defect requires a fresh matrix on the next solve.
        radiation=s.force<=tol && all(i->abs(s.t.raw[i]/s.t.scale[i])<=tol,
                                      CartesianIndices((11,length(s.a))))
        if !reuse || !radiation || isnothing(cached)
            cached=chord_factor(base,old,dt,s)
            builds+=1
        end
        b=vec(Moving.balances(s,dt)./cached.scale)
        candidate=unit_update(base,old,dt,s,cached.factor\b)
        @assert candidate.merit<s.merit || candidate.score<=tol
        radiation || (cached=nothing)
        s=candidate
    end
    error("Probe did not converge")
end

function compare_chord(x,y)
    a,b=x.s,y.s
    temp=maximum(abs(p.T-q.T) for (p,q) in zip(a.t.states,b.t.states))
    abund=maximum(maximum(abs.(p[1:10].-q[1:10]))/r.d.nH_tot
                  for (p,q,r) in zip(a.t.y,b.t.y,a.t.states))
    groups=maximum(maximum(abs.(p.E./q.E.-1)) for (p,q) in zip(a.t.states,b.t.states))
    (;iterations=x.iter,builds=x.builds,held_iterations=y.iter,held_builds=y.builds,
       score=a.score,held_score=b.score,temp,abund,groups,
       velocity=maximum(abs.(a.u.-b.u)),rho=maximum(abs.(a.m.rho./b.m.rho.-1)))
end

function benchmark(source,boundary,tables,root,out,timings)
    (ispath(out)||ispath(timings)) && error("Choose fresh outputs")
    warm=true
    samples(source,boundary,tables,root) do folder,contract,model,j,cfg,data
        case=problem(folder,contract,model,j)
        if warm
            measured(case,false)
            measured(case,true)
            warm=false
        end
        ref=Moving.step(case.base,case.old,case.dt)
        key=(;limit=contract["limit"],step=j)
        prior=nothing
        for order in (false,true)
            GC.gc()
            first=@timed measured(case,order)
            second=@timed measured(case,!order)
            x,y=order ? (second,first) : (first,second)
            @assert x.value.iter==ref.iter && x.value.s.t.raw==ref.t.raw && x.value.s.u==ref.state.u
            stats=compare_chord(x.value,y.value)
            isnothing(prior) ? Experiment.append_row(out,(;key...,stats...)) : (@assert stats==prior)
            prior=stats
            Experiment.append_row(timings,(;key...,held_first=order,seconds=x.time,
                held_seconds=y.time,bytes=x.bytes,held_bytes=y.bytes))
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && benchmark(ARGS...)
