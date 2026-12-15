# Central species balance for a complete TR-BDF2 step. Reconstruct
# the source required by conservation and test that estimate against
# the kinetic equations. Only the diagnostic carries corrected stage
# abundances. The evolving state and the fluxes are never updated.
import ForwardDiff
using LinearAlgebra: I

# At a given stage let z be the abundance where rates are evaluated
# and q the difference from the saved value of z. In fraction units
# the local equation is c + slope*q - h*rates(z+q) = 0.
# History stores conserved species differences from the initial state.
function source_system(a,x0,m0,hist,::Type{T}) where T
    z=T.(a.d.x)
    slope=T(a.new)/a.mass/a.theta
    at_start=(T(a.new)-m0).*x0 .+ (T(a.new)/a.theta).*(z.-x0)
    if a.theta==1
        at_start .-= (one(T)+B_BDF).*hist
    end
    c=(at_start .+ T(a.h).*(T.(a.adv) .+ a.mix))./a.mass
    (;z,c,slope)
end

function next_history(a,x0,m0,z,q)
    a.theta==0.5 || error("Expected a TR stage")
    (eltype(z)(a.new)-m0).*x0 .+ (2*a.new).*((z.-x0) .+ q)
end

function linear_source(a,x0,m0,hist)
    (;z,c,slope)=source_system(a,x0,m0,hist,Float64)
    f(y)=rates(a.d,y;atoms=true)
    r=f(z)
    r==rates(a.d,z) || error("Atomic cache mismatch")
    J=ForwardDiff.jacobian(f,z)
    q=(slope*I-a.h*J) \ (a.h.*r .- c)
    all(isfinite,q) || error("Nonfinite local correction")
    (;z,q,rate=r,source=c .+ slope.*q,storage=c)
end

function wide_source(a,x0,m0,hist)
    (;z,c,slope)=source_system(a,x0,m0,hist,BigFloat)
    f(y)=c .+ slope.*(y.-z) .- a.h.*rates(a.d,y;atoms=true)
    result=local_root(f,z)
    y=result.y
    all(i->y[i]+y[i+1]<1,1:2:5) || error("No neutral complement")
    # Compute this independently from the kinetic rate, not the storage.
    source=a.h.*rates(a.d,y;atoms=true)
    (;z,q=y.-z,source,result.gap,result.iters)
end

function source_pair(out,trial,reference,step,before,cfg,stages;precisions=(128,256))
    x0=before.x_chem[:,1]
    m0=first(stages).prev
    function pair(solve,x)
        a,b=stages
        mid=solve(a,x,m0,nothing)
        hist=next_history(a,x,m0,mid.z,mid.q)
        last=solve(b,x,m0,hist)
        (mid,last)
    end
    # Exclude the compile pass. Log the subsequent cost of both stages.
    warm=pair(linear_source,x0)
    timing=@timed pair(linear_source,x0)
    warm==timing.value || error("Unstable local solve")
    Experiment.append_row(joinpath(out,"cost.csv"),(;trial,reference,step,timing.time,timing.bytes))
    for bits in precisions
        setprecision(BigFloat,bits) do
            wide=pair(wide_source,BigFloat.(x0))
            for (a,l,w) in zip(stages,warm,wide)
                d=a.d
                base=thermal_response(d,d.x,cfg)
                change=thermal_response(d,Float64.(w.z.+w.q),cfg)
                for i in eachindex(x0)
                    row=(;trial,reference,step,bits,a.theta,species=i,a.h,m0,
                         a.new,a.mass,T=d.T,rho=d.ρ,x0=x0[i],x=l.z[i],
                         adv=a.adv[i],mix=a.mix[i],raw=a.h*l.rate[i],
                         required=a.h*a.lhs[i]/a.mass,residual=a.h*a.row[i]/a.mass,
                         storage=l.storage[i],linear=l.source[i],q=l.q[i],
                         kinetic=Float64(w.source[i]),wide_q=Float64(w.q[i]),
                         gap=Float64(w.gap[i]),w.iters,
                         p0=base.p,p=change.p,e0=base.e,e=change.e,ne0=base.ne,ne=change.ne)
                    Experiment.append_row(joinpath(out,"rows.csv"),row)
                end
            end
        end
    end
end

function audit_sources(lit,root,pin,staged,trials,out)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    mkdir(out)
    lines=readlines(joinpath(staged,"matches.csv"))
    startswith(first(lines),"trial,reference,step,") && length(lines)>1 || error("Missing stages")
    for line in lines[2:end]
        fields=split(line,',')
        trial=String(fields[1])
        reference,step=parse.(Int,fields[2:3])
        verify_cloud_inputs(root,pin,[reference])
        path=joinpath(staged,trial,string(step))
        before,c=load_checkpoint(joinpath(trials,trial,"trial-$(step-1).h5"))
        after,b=load_checkpoint(joinpath(trials,trial,"trial-$step.h5"))
        mid,m=load_checkpoint(joinpath(path,"tr-stage-only.h5"))
        endpoint,e=load_checkpoint(joinpath(path,"bins-1.h5"))
        c==b==m==e==cfg && isequal(after,endpoint) && before.step+1==after.step==step &&
            _clock(after)==_clock(archived_cloud_state(root,cfg,reference)) &&
            Titan.State.clock_after(_clock(before)...,after.dt)==_clock(after) ||
            error("Trial clock, endpoint or configuration mismatch")
        L=Experiment.check_layout(before,cfg)
        initial=build_old_stage(before,cfg)
        combined=combine_bdf2_old(before,mid,cfg;bc,old_n=initial)
        stages=(sample_stage(mid,initial,cfg,bc,L,GAMMA*after.dt,0.5),
                sample_stage(after,combined,cfg,bc,L,C2*after.dt,1.))
        source_pair(out,trial,reference,step,before,cfg,stages)
        println((;trial,reference,step))
        flush(stdout)
    end
end
