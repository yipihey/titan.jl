include("ion_dynamics.jl")
const EARLY_ROOT=joinpath(RESTART,"transition","mixed")

function early_segment(series,n)
    n>=292 && return series
    last=first(s for s in (254,260,264,280,292) if n<=s)
    joinpath(EARLY_ROOT,"early$last","leg")
end

function interval(model,state,a,b,n,i,N,out)
    dt=b.dt/N
    field=Dyn.RadiationProfile(a.r,(1-i/N).*a.E.+(i/N).*b.E)
    key=(;step=n,i,N,dt)
    result=try
        Dyn.step(model,state,fill(field,a.nz),dt)
    catch err
        err isa Union{MolecularInventory.NoConvergence,Dyn.MomentumFailure} || rethrow()
        reason=err isa Dyn.MomentumFailure ? "momentum "*err.reason : err.reason
        Experiment.append_row(joinpath(out,"reject.csv"),(;key...,err.row,err.error,reason))
        # Bisect only unresolved intervals. Both halves use the original
        # forcing clock and the second half starts at the accepted midpoint.
        (i-1)/N < (2i-1)/(2N) < i/N || rethrow()
        mid=interval(model,state,a,b,n,2i-1,2N,out)
        return interval(model,mid,a,b,n,2i,2N,out)
    end
    state=result.state
    profile(out,key,state,result.shells)
    summary=(;key...,result.error,result.iter,result.builds,central_T=state.gas[1].T,
        u=state.u[2],rad=state.r[2],heat=sum(s.heat for s in result.shells))
    Experiment.append_row(joinpath(out,"steps.csv"),summary)
    println(summary)
    flush(stdout)
    state
end

function early_driver(series,root,out,start,last,N)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && 235<=start<last<=303 && N>=1
    mkdir(out)
    contract=mixed_trial_contract(TOML.parsefile(joinpath(RESTART,"contract.toml")),200)
    first=native_trial(early_segment(series,start),start,contract)
    model,state=model_setup(root,first)
    profile(out,(;step=start,i=0,N,dt=0.),state)
    a=first.st
    for n in start+1:last
        sample=native_trial(early_segment(series,n),n,contract)
        b=sample.st
        @assert b.r==a.r && sample.cfg==first.cfg
        for i in 1:N
            state=interval(model,state,a,b,n,i,N,out)
        end
        a=b
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && early_driver(ARGS[1:3]...,parse.(Int,ARGS[4:6])...)
