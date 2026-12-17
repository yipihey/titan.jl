# Isolate the ray update using the accepted material and the same duration.
include("ir_schedule.jl")

function prescribed_clock(lit,root,initial,final,out)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    s,cfg=Titan.load_checkpoint(initial)
    last,c=Titan.load_checkpoint(final)
    @assert cfg==c==Titan.load_config(joinpath(root,"config.toml"))
    @assert s.step+1==last.step && s.r==last.r
    @assert Titan.State.clock_after(s.time,s.time_lo,last.dt)==(last.time,last.time_lo)
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    replay_tables(lit,cfg)
    (;w,geo,χ,q,bath)=frozen_medium(s,cfg,bc)
    exact=record_medium(s,cfg,out,w,geo,χ,q,bath)
    for (method,sweep) in ((:constant,Rays.advance!),(:shape,shaped(bath))),
        (start,history) in ((:checkpoint,s.ir_history),(:steady,exact.history)),
        bins in (1,2,4,8,16,32)
        h=history
        field=nothing
        for _ in 1:bins
            h,field=frozen_step(geo,h,χ,q,last.dt/bins,sweep)
        end
        low=minimum((bath+h[i,d])+h[i,d+2] for i in axes(h,1),d in 1:2)
        for k in 1:s.nz
            flux=C_LIGHT*field.power_c[k+1]/face_area(s.r[k+1],true)
            Experiment.append_row(joinpath(out,"sweep.csv"),(;method,start,bins,k,
                dt=last.dt/bins,flux,energy=bath+field.energy[k],low))
        end
    end
end

prescribed_clock(ARGS...)
