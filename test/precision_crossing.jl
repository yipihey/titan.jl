# Offline event prediction from previous accepted speeds only. The next
# accepted clock supplies a common integration limit, never a predictor.
include("precision_branch_grid.jl")

function first_zero(x,y,z,b,a,quadratic)
    0<z<y || return Inf
    s=(z-y)/a
    c=quadratic ? (s-(y-x)/b)/(a+b) : 0.
    v=s+c*a
    d=v*v-4c*z
    d>=0 && sqrt(d)>v ? 2z/(sqrt(d)-v) : Inf
end

function predict(lit,root,out,model;start=1103,face=13)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    manifest=joinpath(root,"pin","prefix.sha256")
    span=start-2:start+1
    stop,cfg,bc=verified_replay_context(root,manifest,span)
    x,y,z=[archived_cloud_state(root,cfg,i) for i in start-2:start]
    @assert 2<=face<=z.nz && z.w[face]>0 && iszero(stop.w[face])
    goals=if model in ("linear","quadratic")
        dt,j=findmin([first_zero(x.w[j],y.w[j],z.w[j],y.dt,z.dt,model=="quadratic")
                      for j in eachindex(z.w)])
        @assert j==face && 0<dt<min(z.dt_next,stop.dt)
        println((;model,j,dt))
        [Titan.State.clock_after(_clock(z)...,dt),_clock(stop)]
    else
        n=parse(Int,model)
        @assert ispow2(n) && z.dt_next==stop.dt
        [Titan.State.clock_after(_clock(z)...,stop.dt*i/n) for i in 1:n]
    end
    @assert last(goals)==_clock(stop)
    flush(stdout)
    solve_grid(lit,root,out,z,cfg,bc,goals,false,true)
    @assert _clock(z)==_clock(stop)
    verify_cloud_inputs(root,manifest,span)
end

if first(ARGS)=="--event"
    start,face=parse.(Int,ARGS[2:3])
    lit,root,out=ARGS[4:6]
    for model in ARGS[7:end]
        predict(lit,root,joinpath(out,model),model;start,face)
    end
else
    predict(ARGS...)
end
