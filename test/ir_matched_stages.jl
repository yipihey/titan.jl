# Reconstruct accepted two-sided IR stages without a new coupled solve.
include("hot_background.jl")
include("../scripts/cloud_gas_rows.jl")
include("install_ir_interface.jl")

function record_beams(out,row,sink,w,stage,bc,dt,cfg)
    @assert iszero(row.band_edge) && w.ur==w.uθ && cfg.radiation.reconstruct_ir
    g=stage.grid.disk
    @assert g.rings==1 && iszero(first(w.rθ))
    b=sink[:ir_match]
    @assert b.predicted==sink[:ir_power_c] && all(iszero,sink[:ir_shift])
    χ=similar(w.dθ)
    q=similar(χ)
    _ir_coefficients!(χ,q,w,bc,row.bath,true)
    @assert χ==sink[:ir_chi]
    h=C_LIGHT*row.theta*dt
    # Integrate again with the jumps inserted at the incoming ends.
    # The coupled replay superposes homogeneous responses instead.
    power=zeros(length(w.rθ))
    check=check_beams(g,stage.old,h,row.bath,χ,q,b.b,sink[:ir_trial];power)
    index=(;row.parts,row.seq,row.theta)
    Experiment.append_row(joinpath(out,"beams.csv"),(;index...,h,check...,
        b.iterations,b.pressure,b.mismatch,active=length(b.faces)))
    for k in eachindex(χ)
        j=k+1
        tie=j==length(w.rθ) ? 1. : _face_tie(w,1,j,cfg.radiation)
        target=j==length(w.rθ) ? row.net*row.A/C_LIGHT :
            _ir_face_power(w,j,w.f_edd[1,j],tie,0.)
        Experiment.append_row(joinpath(out,"medium.csv"),(;index...,k,r=w.rθ[j],
            chi=χ[k],emit=q[k],jump=b.b[j],tie,target,predicted=b.predicted[j],
            matched=b.lab[j],direct=power[j],comoving=w.Fθ[1,j]))
    end
end

function accepted_beams(lit,root,folder,out,finish)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    window=finish-1:finish
    pin=joinpath(root,"pin","prefix.sha256")
    target,cfg,bc=verified_replay_context(root,pin,window)
    initial=archived_cloud_state(root,cfg,first(window))
    replay_tables(lit,cfg)
    L=Experiment.check_layout(initial,cfg)
    mkdir(out)
    observe(args...)=record_beams(out,args...)
    for parts in (1,2,4)
        prev=initial
        for seq in 1:parts
            dir=joinpath(folder,string(parts))
            step=prev.step+1
            tr,c=Titan.load_checkpoint(joinpath(dir,"tr-only-$step.h5"))
            last,d=Titan.load_checkpoint(joinpath(dir,"trial-$step.h5"))
            @assert c==d==cfg && prev.r==tr.r==last.r && last.step==step
            @assert _clock(last)==Titan.State.clock_after(_clock(prev)...,last.dt)
            measure_surface(joinpath(out,"surface.csv"),cfg,bc,L,prev,tr,last,
                            parts,seq;observe,verify_history=true)
            prev=last
        end
        @assert _clock(prev)==_clock(target)
    end
    verify_cloud_inputs(root,pin,window)
end

install_interface()
Base.invokelatest(accepted_beams,ARGS[1:4]...,parse(Int,ARGS[5]))
