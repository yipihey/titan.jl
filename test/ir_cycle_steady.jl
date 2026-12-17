# Null experiment for an observed cycle. An independently integrated
# stationary intensity should be invariant under any positive durations.
include("ir_schedule.jl")

function stationary_cycle(lit,root,out,start,stop)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1 && start<stop
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    replay_tables(lit,cfg)
    s=archived_cloud_state(root,cfg,start)
    steps=[archived_cloud_state(root,cfg,n).dt for n in start+1:stop]
    (;w,geo,χ,q,bath)=frozen_medium(s,cfg,bc)
    exact=record_medium(s,cfg,out,w,geo,χ,q,bath)
    g=geo.disk
    @assert all(isfinite,exact.energy) && isfinite(exact.defect)
    trial(args...)=Rays.advance!(args...;profile_bath=bath)
    open(joinpath(out,"stationary.csv"),"w") do io
        header=true
        for (method,sweep) in ((:constant,Rays.advance!),(:shape,trial)),
            (schedule,times) in ((:original,steps),(:uniform,fill(sum(steps)/length(steps),length(steps)))),
            bins in (1,2,4,8,16)
            h=copy(exact.history)
            for (index,interval) in enumerate(times)
                field=nothing
                for _ in 1:bins
                    h,field=frozen_step(geo,h,χ,q,interval/bins,sweep)
                end
                low=minimum((bath+h[i,d])+h[i,d+2] for i in axes(h,1),d in 1:2)
                for k in 1:s.nz
                    flux=C_LIGHT*field.power_c[k+1]/face_area(s.r[k+1],true)
                    row=(;method,schedule,bins,index,interval,k,flux,low,
                         energy=bath+field.energy[k],steady=bath+exact.energy[k],exact.defect)
                    header && println(io,join(keys(row),","))
                    header=false
                    println(io,join(values(row),","))
                end
            end
        end
    end
end

stationary_cycle(ARGS[1:3]...,parse.(Int,ARGS[4:5])...)
