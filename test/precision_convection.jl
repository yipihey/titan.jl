# Recover the state-dependent turbulent terms from both accepted stages.
# No call to advance_step! and no update of the held H2 field.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("tdc_stage_budget.jl")
using Titan.Gravity: binding_quadratic
using Titan.Trbdf2: _cb
using LinearAlgebra: BLAS

# Separate the turbulent share of kstar from bulk motion and self-gravity.
# The sum must recover the actual correction added in the gas equation.
function history_check(a,tr,old,mid,dm)
    n=a.nz
    m=old.dm
    ms=mid.dm
    k=[B_BDF*(1+B_BDF)*binding_quadratic(i,a.r,tr.m,a.m,(tr.rho[i]-a.rho[i])*old.dV[i]) for i in 1:n]
    corr=zeros(n+1)
    for j in 2:n
        x,y,z=mass(m,j),mass(dm,j),mass(ms,j)
        du=(z*mid.u[j]^2-_cb(y*tr.u[j]^2,x*a.u[j]^2))/2
        k[j-1]+=du/2
        k[j]+=du/2
        corr[j]=z*mid.w[j]^2-_cb(y*tr.w[j]^2,x*a.w[j]^2)
    end
    k[n]+=(ms[n]/2*mid.u[n+1]^2-_cb(dm[n]/2*tr.u[n+1]^2,m[n]/2*a.u[n+1]^2))/2
    for j in 2:n
        k[j-1]+=corr[j]/2
        k[j]+=corr[j]/2
    end
    @assert k==mid.kstar
    corr
end

function analyze(root,path,out,parts,start,j)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    stop,cfg,bc=verified_replay_context(root,joinpath(root,"pin","prefix.sha256"),start:start+1)
    @assert cfg.hydro.compatible_gravity_work && cfg.convection.enabled
    a=archived_cloud_state(root,cfg,start)
    L=Experiment.check_layout(a,cfg)
    @assert 2<=j<=a.nz && a.w[j]>0 && iszero(stop.w[j])
    energy(m,v)=sum(mass(m,i)*v[i]^2 for i in 2:a.nz)
    for i in 1:parts
        step=start+i
        tr,c=Titan.load_checkpoint(joinpath(path,"tr-only-$step.h5"))
        b,d=Titan.load_checkpoint(joinpath(path,"trial-$step.h5"))
        @assert cfg==c==d && b.step==step && a.r==tr.r==b.r
        @assert b.dt>0 && Titan.State.clock_after(_clock(a)...,b.dt)==_clock(b)
        old=build_old_stage(a,cfg)
        mid=combine_bdf2_old(a,tr,cfg;bc,old_n=old)
        t=stage_data(tr,old,cfg,bc,L,GAMMA*b.dt,.5,j)
        u=stage_data(b,mid,cfg,bc,L,C2*b.dt,1.,j)
        corr=history_check(a,tr,old,mid,t.dm)
        for (r,weight,face,total) in ((t,1+B_BDF,0.,0.),(u,1.,corr[j],sum(corr)))
            Experiment.append_row(out,(;parts,i,step,j,weight,face,total,
                start=energy(old.dm,a.w),finish=energy(u.dm,b.w),r.values...))
        end
        a=b
    end
    @assert _clock(a)==_clock(stop) && (parts!=1 || isequal(a,stop))
end

start,face = if first(ARGS)=="--event"
    popfirst!(ARGS)
    parse(Int,popfirst!(ARGS)),parse(Int,popfirst!(ARGS))
else
    1103,13  # original Run 99 replay
end
mkdir(ARGS[4])
replay_tables(ARGS[1],ARGS[2])
for k in ARGS[5:end]
    n=k in ("linear","quadratic") ? 2 : parse(Int,k)
    analyze(ARGS[2],joinpath(ARGS[3],k),joinpath(ARGS[4],"$k.csv"),n,start,face)
end
