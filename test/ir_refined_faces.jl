# Diagnose a single refined interval. Unlike a recorded projection experiment,
# all paths retain the exact accepted angular seed at the initial time.
include("ir_face_balance.jl")

# Recover the change in each stored half-chord mean going into the
# sweep, before the opacity and gain factors act on the perturbation.
function pulse(io,parts,step,j,dt,ir,prior,chi,q,result)
    g=ir.grid.disk
    @assert g.rings==1
    for i in 1:32
        p=g.offset[i]+32
        diff(d)=(ir.old[p,d]-prior[p,d])+(ir.old[p,d+2]-prior[p,d+2])
        row=(;parts,step,j,dt,k=i,chi=chi[i],source=q[i],gain=result.full.gains[i],
            inward=diff(1),outward=diff(2),length=g.length[p],area=g.area[i],
            raw32=result.shell32.raw[33],raw=result.full.raw[33])
        position(io)==0 && println(io,join(keys(row),','))
        println(io,join(values(row),','))
    end
end

function refined_faces(lit,root,stages,out,finish)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    window=finish-1:finish
    pin=joinpath(root,"pin","prefix.sha256")
    target,cfg,bc=verified_replay_context(root,pin,window)
    start=archived_cloud_state(root,cfg,finish-1)
    L=Experiment.check_layout(start,cfg)
    replay_tables(lit,cfg)
    @assert all(!ispath(out*s) for s in ("",".surface.csv",".pulse.csv"))
    open(out*".pulse.csv","w") do io
        for parts in (1,2,4)
            prev=start
            clean=start.ir_history
            for seq in 1:parts
                step=prev.step+1
                dir=joinpath(stages,string(parts))
                mid,c=load_checkpoint(joinpath(dir,"tr-only-$step.h5"))
                last,d=load_checkpoint(joinpath(dir,"trial-$step.h5"))
                @assert c==d==cfg && last.step==step
                record(j,dt)=(args...)->pulse(io,parts,step,j,dt,args...)
                clean=probe_step(out,parts,prev,mid,last,cfg,bc,L,parts,seq,clean;observer=record)
                prev=last
            end
            @assert _clock(prev)==_clock(target)
            parts==1 && @assert isequal(prev,target)
            println("Verified $parts steps to ",_clock(prev))
            flush(stdout)
        end
    end
    verify_cloud_inputs(root,pin,window)
end

refined_faces(ARGS[1:4]...,parse(Int,ARGS[5]))
