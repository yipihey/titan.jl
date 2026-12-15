# Compare starting points in the same restricted equations and coordinates.
using SHA, Serialization, LinearAlgebra
include("lw_diagnostic_setup.jl")
include("stream_lw_midpoint.jl")
include("lw_moment_test.jl")
include("lw_probe_source.jl")
include("lw_formal_guess.jl")

function trial_guesses(lit,root,pin,trace,out,mode,steps,predict)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    mkdir(out)
    for k in steps
        dir=joinpath(trace,string(k))
        mid=nothing
        for row in readlines(joinpath(dir,"angular.csv"))[end-1:end]
            solve=parse(Int,split(row,',')[2])
            x=deserialize(joinpath(dir,"stage-$solve.jls"))
            @assert x.st.step+1==k && last(split(row,','))=="true"
            replay_rays(x)
            L=Experiment.check_layout(x.st,cfg)
            if x.theta==0.5
                y,shift=shifted_stage(x,cfg)
                mid=x.st
            else
                @assert x.theta==1
                y=(;st=copy(x.st),x.old,x.grid,x.dt,x.theta)
                shift=zeros(x.st.nz)
                y.st.E[3,:].=mid.E[3,:]
                y.st.F[3,:].=mid.F[3,:]
            end
            # Start from the reference guess, then change only the
            # energy and flux guess. Use the steady moments as a
            # predictor for the endpoint, without assuming stationarity
            # in the time-dependent residual.
            a=formal_guess(y.st,y,cfg,bc,L,mode)
            for j in 1:y.st.nz
                Experiment.append_row(joinpath(out,"guess.csv"),
                    (;step=k,solve,k=j,x.theta,start=y.st.E[3,j]-shift[j],
                      J_energy=a.E[j],H_flux=a.F[j+1],h=a.h[j+1]))
            end
            if predict
                y.st.E[3,:].=a.E.+shift
                y.st.F[3,:].=a.F
            end
            result=lw_probe(y,cfg,bc,solve,mkdir(joinpath(out,"$k-$solve")),8,Val(:response))
            endE=result.st.E[3,:].-shift
            Experiment.append_row(joinpath(out,"result.csv"),
                (;step=k,solve,x.theta,result.entry.status,result.entry.iter,
                  central=endE[1],nonpositive=count(<=(0),endE)))
        end
    end
    verify_cloud_inputs(root,pin,0,23)
end

predict=last(ARGS)!="--control"
predict || pop!(ARGS)
length(ARGS)>=7 || error("Expected TABLES RUN PIN TRACE OUT SOURCE STEPS... [--control]")
install_source(ARGS[6],ARGS[2])
install_formal_guess()
Base.invokelatest(trial_guesses,ARGS[1:6]...,parse.(Int,ARGS[7:end]),predict)
