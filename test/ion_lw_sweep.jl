# A predictor for outward, optically thin LW transport. Never accept
# a frozen solve as a physical step. Moving.step re-evaluates the entire
# closure, pressure work, chemistry, columns, force and energy equations.
include("ion_chemical_clock.jl")

function sweep_seed(result,dt,goal;limit=64)
    (;m,t,state)=result
    g=m.cells[1].pt.g_lw
    @assert g==3 && iszero(m.bath[g]) && iszero(m.dipole[g])
    n=length(t.states)
    C=Transport.C_LIGHT
    E=Vector(state.E[g,:])
    depth,source,f=similar(E),similar(E),similar(E)
    h=zeros(n+1)
    for (k,s) in enumerate(t.states)
        depth[k]=m.rho[k]*s.rates.χ[g]
        if k>1
            tau=(depth[k-1]*m.width[k-1]+depth[k]*m.width[k])/2
            tau<=m.rad.flux_tie_lo || return state,0
        end
    end
    best=maximum(abs.(t.raw[14,:]./t.scale[14,:]))
    best<=goal && return state,0
    trial=Matrix(state.E)
    change=zeros(n)
    for i in 1:limit
        for (k,s) in enumerate(t.states)
            a=s.rates
            _,source[k]=Transport._angular_coefficients(m.rho[k],s.T,E[k],a.χ[g],
                a.planck[g],a.emission[g],a.scattering[g],nothing)
        end
        v=Transport.bezier_eddfac!(f,h,m.r,depth,source;I_out=0.,inner_reflect=true,spherical=true)
        h[end]=v.g_out
        all(x->0<=x<=1,view(h,2:n+1)) || return state,i
        score=0.
        incoming=correction=0.
        for k in 1:n
            # Use the flux *difference* from the predictor. Static
            # source terms and the swept old energy cancel identically.
            speed=m.area[k+1]*C*h[k+1]
            out=speed*E[k]-t.power[g,k+1]
            scale=dt/m.volume[k]
            sink=1+t.states[k].absorbed[g]/state.E[g,k]
            residual=t.raw[14,k]+sink*(E[k]-state.E[g,k])+scale*(out-incoming)
            score=max(score,abs(residual)/t.scale[14,k])
            change[k]=(scale*correction-residual)/(sink+scale*speed)
            incoming=out
            correction=speed*change[k]
        end
        if score<best
            best=score
            trial[g,:].=E
        end
        best<=goal && return merge(state,(E=trial,)),i
        E.+=change
        all(x->0<x<Inf,E) || return state,i
    end
    merge(state,(E=trial,)),limit
end

# Split only the construction of a starting guess. The initial tolerance
# is the square root of the material residual target. It is chosen as a
# test of how early to switch, and still requires both physical vetoes.
function predict(base,old,dt,path,pass;polish,allowance,observer,seed=old,tol=1.e-8)
    trace=NamedTuple[]
    preliminary=Moving.step(base,old,dt;polish,allowance=sqrt(tol),tol,seed,observer=x->push!(trace,x))
    guess,sweeps=sweep_seed(preliminary,dt,allowance)
    # Save the two distinct evaluations at the handoff in a separate
    # table. Count a full Newton correction only if a matrix was solved.
    for row in trace[1:end-1]
        observer(row)
    end
    offset=preliminary.iter
    function verify(x)
        if iszero(x.iter)
            Experiment.append_row(path,(;pass,offset,sweeps,before=last(trace).score,
                after=x.score,other=x.other,force=x.force))
        end
        observer(merge(x,(iter=x.iter+offset,)))
    end
    result=Moving.step(base,old,dt;polish,allowance,tol,seed=guess,observer=verify)
    merge(result,(iter=result.iter+offset,))
end

function matched(a,run,out,n,mode)
    path=joinpath(run,"step-$(n-1)","checkpoint")
    point=IonCheckpoint.read_checkpoint(path,a.contract)
    @assert point.start==n-1 && point.mass==a.base.mass
    dt=IonCheckpoint.read_checkpoint(joinpath(run,"step-$n","checkpoint"),a.contract).dt
    folder=joinpath(out,"$mode-$n")
    mkdir(folder)
    lines=Lines.H2Coupling(a.data,length(a.base.mass))
    pass=0
    function solve(base,old,step;kwargs...)
        pass+=1
        mode=="direct" && return Moving.step(base,old,step;kwargs...)
        predict(base,old,step,joinpath(folder,"sweep.csv"),pass;kwargs...)
    end
    key=(n=n-1,i=1,N=1,dt=dt)
    t=@timed moving_attempt(folder,key,a.base,point.state,lines,a.cfg,point.held;
        solve,allowance=a.contract["allowance"])
    Experiment.append_row(joinpath(out,"timings.csv"),(;mode,n,t.time,t.bytes,t.gctime,t.compile_time))
end

function experiment(root,tables,run,out,steps)
    a=origin_seed(root,tables)
    a.contract["driver"]["ion_chemical_clock"]=Experiment.digest(joinpath(@__DIR__,"ion_chemical_clock.jl"))
    a.contract["limit"]=.01
    a.contract["allowance"]=a.cfg.solver.h2_coupling_tol
    mkdir(out)
    for (i,n) in enumerate(steps)
        for mode in (isodd(i) ? ("direct","sweep") : ("sweep","direct"))
            matched(a,run,out,n,mode)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=5 || error("Expected ORIGINAL TABLES VERIFIED_RUN OUTPUT STEPS...")
    experiment(ARGS[1:4]...,parse.(Int,ARGS[5:end]))
end
