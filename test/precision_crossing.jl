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

function predict(lit,root,out,model)
    @assert model in ("linear","quadratic")
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    manifest=joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc=verified_replay_context(root,manifest,1101:1104)
    x,y,z=[archived_cloud_state(root,cfg,i) for i in 1101:1103]
    dt,j=findmin([first_zero(x.w[j],y.w[j],z.w[j],y.dt,z.dt,model=="quadratic")
                  for j in eachindex(z.w)])
    @assert j==13 && 0<dt<min(z.dt_next,stop.dt)
    println((;model,j,dt))
    goals=[Titan.State.clock_after(_clock(z)...,dt),_clock(stop)]
    solve_grid(lit,root,out,z,cfg,bc,goals,false,true)
    @assert _clock(z)==_clock(stop)
    verify_cloud_inputs(root,manifest,1101:1104)
end

predict(ARGS...)
