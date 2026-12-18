# Reconstruct the frame-corrected transport through every fixed face.
include("hot_background.jl")

function angular_flux(lit,root,data)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    pin=joinpath(root,"pin","prefix.sha256")
    target,base,bc=verified_replay_context(root,pin,1021:1022)
    replay_tables(lit,base)
    for p in (2,4), profile in ("flat","shaped")
        dir=joinpath(data,"$p-$profile")
        a,cfg=Titan.load_checkpoint(joinpath(dir,"initial.h5"))
        @assert cfg.radiation.ir_rings==p && a.step==1021
        L=Experiment.check_layout(a,cfg)
        surface=joinpath(dir,"surface.csv")
        faces=joinpath(dir,"faces.csv")
        @assert !ispath(surface) && !ispath(faces)
        function observe(row,sink,w,stage,bc,dt,cfg)
            @assert w.ur==w.uθ && iszero(row.band_edge)
            internal_faces(faces,row,sink,w,cfg)
        end
        for i in 1:countlines(joinpath(dir,"sequence.csv"))-1
            mid,c=Titan.load_checkpoint(joinpath(dir,"tr-$(1021+i).h5"))
            b,d=Titan.load_checkpoint(joinpath(dir,"trial-$(1021+i).h5"))
            @assert c==cfg==d && a.r==mid.r==b.r && a.step+1==b.step==1021+i
            @assert _clock(b)==Titan.State.clock_after(_clock(a)...,b.dt)
            measure_surface(surface,cfg,bc,L,a,mid,b,p,i;observe,verify_history=true)
            a=b
        end
        @assert _clock(a)==_clock(target)
    end
end
angular_flux(ARGS...)
