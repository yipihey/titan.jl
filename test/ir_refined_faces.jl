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

function refined_faces(lit,root,stages,out,finish;counts=(1,2,4),native_window=false)
    @assert all(!ispath(out*s) for s in ("",".surface.csv",".pulse.csv"))
    io=native_window ? nothing : open(out*".pulse.csv","w")
    clean=nothing
    try
        replay_ir_stages(lit,root,stages,finish,counts;native_window,control=true) do cfg,bc,L,prev,mid,last,parts,seq
            seq==1 && (clean=prev.ir_history)
            record(j,dt)=(args...)->pulse(io,parts,last.step,j,dt,args...)
            observer=isnothing(io) ? nothing : record
            clean=probe_step(out,parts,prev,mid,last,cfg,bc,L,parts,seq,clean;observer)
        end
    finally
        isnothing(io) || close(io)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && refined_faces(ARGS[1:4]...,parse(Int,ARGS[5]))
