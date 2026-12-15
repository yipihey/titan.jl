# Offline conditional TR solve. Vary only the stage duration on copies
# of the recorded material state. Never write a restart or advance time.
using SHA, Serialization, LinearAlgebra
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use an isolated process")
include("lw_diagnostic_setup.jl")
include("stream_lw_midpoint.jl")
include("lw_moment_test.jl")

include("lw_probe_source.jl")

function sensitivity(st,y,cfg,bc,L,shift,out)
    n=st.nz
    a=lw_rows(st,y,cfg,bc,L)
    b=lw_system(st,y,cfg,bc,L,Val(:response))
    scale=vec(sum(abs,b.J;dims=2))
    A=b.J./scale
    rhs=-a.rows[b.indices]./scale
    # z maps scaled row perturbations to the fractional change in the
    # central endpoint, including the reversal of the TR coordinate shift.
    central=st.E[3,1]-shift[1]
    e=zeros(2n+1)
    e[1]=st.E[3,1]/central
    z=transpose(A)\e
    @assert all(isfinite,z) && norm(transpose(A)*z-e,Inf)<=
        16length(e)*eps()*opnorm(A,1)*norm(z,Inf)
    # With all fields held fixed the storage term is proportional to 1/dt.
    storage=[(st.E[3,k]*y.old.dV[k]-y.old.E_vol[3,k])/y.dt for k in 1:n]
    for i in eachindex(z)
        Experiment.append_row(joinpath(out,"adjoint.csv"),
            (;i,scale=scale[i],rhs=rhs[i],z=z[i],storage=i<=n ? storage[i] : 0.))
    end
    (;gain=norm(z,1),peak=argmax(abs.(z)),derivative=dot(view(z,1:n),storage./view(scale,1:n)),
      correction=dot(z,rhs))
end

function durations(lit,root,pin,trace,out,mode,step,exponents)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    dir=joinpath(trace,string(step))
    row=split(readlines(joinpath(dir,"angular.csv"))[end-1],',')
    solve=parse(Int,row[2])
    x=deserialize(joinpath(dir,"stage-$solve.jls"))
    @assert x.st.step+1==step && x.theta==0.5 && last(row)=="true"
    L=Experiment.check_layout(x.st,cfg)
    mkdir(out)
    for p in exponents
        @assert p>=0
        replay_rays(x)
        temp=mkdir(joinpath(out,string(p)))
        shifted,shift=shifted_stage(x,cfg)
        y=merge(shifted,(;dt=ldexp(x.dt,-p)))
        result=lw_probe(y,cfg,bc,solve,temp,8,Val(:response))
        st=result.st
        endpoint=st.E[3,:].-shift
        diagnostic=sensitivity(st,y,cfg,bc,L,shift,temp)
        Experiment.append_row(joinpath(out,"duration.csv"),
            (;step,solve,mode,p,y.dt,start=shift[1],mean=st.E[3,1]/2,
              central=endpoint[1],nonpositive=count(<=(0),endpoint),result.entry.iter,
              result.entry.status,diagnostic...))
    end
    verify_cloud_inputs(root,pin,0,23)
end

length(ARGS)>=8 || error("Expected TABLES RUN PIN TRACE OUT MODE STEP POWERS...")
install_source(ARGS[6],ARGS[2])
Base.invokelatest(durations,ARGS[1:6]...,parse(Int,ARGS[7]),parse.(Int,ARGS[8:end]))
