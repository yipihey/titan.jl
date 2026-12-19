# Recover the signed outer IR power from both moment and angular solutions.
include("../scripts/cloud_ledger_rows.jl")
using Titan.MultigroupRad: planck_dB_group_fracs!
using Titan.Constants: A_RAD
using LinearAlgebra: BLAS

function surface_row(sink,w,cfg,bc,L,parts,seq,θ,seconds)
    T=bc.T_rad_outer
    @assert bc.rad_outer==:cmb && bc.outer_kind==:inflow && T==cfg.radiation.t_cmb
    @assert cfg.mesh.mode==:eulerian && cfg.radiation.matched_ir && cfg.radiation.transient_ir
    dip=planck_dB_group_fracs!(zeros(L.ng),T,L.ng,cfg.radiation.edges_ev)
    dip .*= (4/3)*A_RAD*T^4
    bath=sink[:ir_bath]
    A=w.Aθ[end]
    u=w.uθ[end]
    @assert w.ur[end]==u==bc.u_outer && u<0
    edge=dip[1]-(4/3)*bath
    adv=A*u*bath
    work=A*u*(w.f_edd[1,end]*w.Eθ[1,end])
    F=w.Fθ[1,end]
    lab=A*(F+u*edge)+adv+work
    formal=C_LIGHT*sink[:ir_power_c][end]
    mismatch=(lab-formal)/A
    @assert mismatch==sink[:residual][length(w.dθ)*L.neqn+idx_F(L,1)]
    tau=sink[:ir_chi].*diff(w.rθ)
    (;parts,seq,theta=θ,seconds,T,bath,A,u,
        incident=C_LIGHT*bath/4,comoving=F,advection=adv/A,pressure=work/A,
        band_edge=u*edge,net=lab/A,angular=formal/A,mismatch,
        outer_excess=(w.Eθ[1,end]-bath)/bath,ratio32=w.Eθ[1,32]/bath,
        min_ratio=minimum(w.Eθ[1,:])/bath,outer_tau=tau[end],tau32_out=sum(tau[33:end]),
        energy=lab*seconds,defect=(lab-formal)*seconds)
end

function surface_bands(bands,index,row,w,cfg)
    theta=row.theta
    ng,edges=cfg.radiation.ngroups,cfg.radiation.edges_ev
    bath=Titan.MultigroupRad.planck_group_fracs!(zeros(ng),row.T,ng,edges)
    bath .*= A_RAD*row.T^4
    dip=planck_dB_group_fracs!(zeros(ng),row.T,ng,edges)
    dip .*= (4/3)*A_RAD*row.T^4
    for g in 1:ng
        energy=w.Eθ[g,end]
        pressure=w.f_edd[g,end]*energy
        comoving=w.Fθ[g,end]
        net=comoving+row.u*(dip[g]-(4/3)*bath[g])+row.u*bath[g]+row.u*pressure
        g==1 && @assert abs(net-row.net) <= 8eps(abs(comoving))
        Experiment.append_row(bands,(;index...,theta,group=g,energy,pressure,comoving,
            incident=C_LIGHT*bath[g]/4,net))
    end
end

function measure_surface(path,cfg,bc,L,a,tr,b,parts,seq;observe=nothing,verify_history=false)
    old=build_old_stage(a,cfg)
    mid=combine_bdf2_old(a,tr,cfg;bc,old_n=old)
    for (st,o,dt,θ,weight) in ((tr,old,GAMMA*b.dt,.5,1+B_BDF),(b,mid,C2*b.dt,1.,1.))
        sink=_line_snapshot(st,o,cfg,bc,L,dt,θ,nothing)
        if verify_history
            field=Titan.TimeRays.endpoint!(similar(st.ir_history),o.ir,sink[:ir_trial],θ)
            @assert isequal(field,st.ir_history)
        end
        w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
        row=surface_row(sink,w,cfg,bc,L,parts,seq,θ,weight*dt)
        Experiment.append_row(path,row)
        isnothing(observe) || observe(row,sink,w,o.ir,bc,dt,cfg)
    end
end

function internal_faces(faces,row,sink,w,cfg)
    # Save the angular solution before the history projection.
    for j in 2:length(w.rθ)-1
        area=w.Aθ[j]
        angular=C_LIGHT*sink[:ir_power_c][j]/area
        weight=Titan.Residuals._face_tie(w,1,j,cfg.radiation)
        net=C_LIGHT*Titan.Residuals._ir_face_power(w,j,w.f_edd[1,j],weight,0.)/area
        Experiment.append_row(faces,(;row.parts,row.seq,row.theta,face=j,r=w.rθ[j],
            comoving=w.Fθ[1,j],net,angular,weight,ratio=w.Eθ[1,j-1]/row.bath))
    end
end

function window_background(lit,root,dir,path,start,stop;beam_check=nothing)
    @assert !ispath(path) && BLAS.get_num_threads()==Threads.nthreads()==1
    @assert start<stop
    pin=joinpath(root,"pin","prefix.sha256")
    _,cfg,bc=verified_replay_context(root,pin,start:stop)
    initial=archived_cloud_state(root,cfg,start)
    replay_tables(lit,cfg)
    L=Experiment.check_layout(initial,cfg)
    bands=joinpath(dirname(path),"bands.csv")
    faces=joinpath(dirname(path),"faces.csv")
    @assert !ispath(bands) && !ispath(faces) && path ∉ (bands,faces)
    function observe(row,sink,w,stage,bc,dt,cfg)
        surface_bands(bands,(;row.parts,row.seq),row,w,cfg)
        @assert iszero(row.band_edge) && w.ur==w.uθ
        isnothing(beam_check) || beam_check(row,sink,w,stage,bc,dt,cfg)
        internal_faces(faces,row,sink,w,cfg)
    end
    for parts in (1,2,4)
        a=initial
        folder=joinpath(dir,string(parts))
        next=start+1
        for seq in 1:countlines(joinpath(folder,"sequence.csv"))-1
            tr,c=Titan.load_checkpoint(joinpath(folder,"tr-$(start+seq).h5"))
            b,d=Titan.load_checkpoint(joinpath(folder,"trial-$(start+seq).h5"))
            @assert c==d==cfg && a.r==tr.r==b.r && b.step==start+seq
            @assert _clock(b)==Titan.State.clock_after(_clock(a)...,b.dt)
            target=archived_cloud_state(root,cfg,next)
            @assert _clock(a)<_clock(b)<=_clock(target)
            if _clock(b)==_clock(target)
                if parts==1 && isnothing(beam_check)
                    @assert isequal(b,target)
                end
                next+=1
            end
            measure_surface(path,cfg,bc,L,a,tr,b,parts,seq;observe,verify_history=true)
            a=b
        end
        @assert next==stop+1
    end
    verify_cloud_inputs(root,pin,start:stop)
end

function background(lit,data,path;control=false,step=790,observe=nothing)
    @assert !ispath(path) && BLAS.get_num_threads()==Threads.nthreads()==1
    root=control ? data : joinpath(data,"cloud")
    if control
        @assert step>0
        manifest = isfile(joinpath(root,"pin","prefix.sha256")) ?
            joinpath(root,"pin","prefix.sha256") : joinpath(root,"inputs.sha256")
        verify_cloud_inputs(root,manifest,step-1:step)
    end
    source=control ? joinpath(root,@sprintf("ck/ck_%09d.h5",step-1)) : joinpath(data,"late","initial.h5")
    initial,cfg=Titan.load_checkpoint(source)
    tables=replay_tables(lit,cfg)
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    L=Experiment.check_layout(initial,cfg)
    if control
        @assert initial.step==step-1
        target=archived_cloud_state(root,cfg,step)
        b=copy(initial)
        tr=copy(initial)
        nk=NKWorkspace(L.neqn,b.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines=H2Coupling(tables,b.nz)
        res=advance_step!(b,nk,cfg,bc,L;lines,st_g_out=tr)
        @assert res.ok && res.mode==:trbdf2 && isequal(b,target)
        measure_surface(path,cfg,bc,L,initial,tr,b,1,1;observe)
        return
    end
    @assert initial.step==706 && cfg.radiation.compensated_exchange
    for parts in (1,2,4)
        a=initial
        for seq in 1:parts
            tr,c=Titan.load_checkpoint(joinpath(data,"original",string(parts),"tr-only-$seq.h5"))
            b,d=Titan.load_checkpoint(joinpath(data,"late",string(parts),"trial-$(706+seq).h5"))
            @assert c==d==cfg && a.r==tr.r==b.r
            @assert _clock(b)==Titan.State.clock_after(_clock(initial)...,initial.dt_next*(seq/parts))
            measure_surface(path,cfg,bc,L,a,tr,b,parts,seq;observe)
            a=b
        end
    end
end

# Both IR closures use the same saved pre-step state, TR stage and
# accepted endpoint. A bin can take several accepted advances.
function replay_ir_stages(visit,lit,root,folder,finish,counts;native_window=false,control=false)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    window=finish-1:finish
    pin=joinpath(root,"pin","prefix.sha256")
    target,cfg,bc=verified_replay_context(root,pin,window)
    initial=archived_cloud_state(root,cfg,first(window))
    replay_tables(lit,cfg)
    L=Experiment.check_layout(initial,cfg)
    for parts in counts
        prev=initial
        dir=joinpath(folder,native_window ? "bins-$parts" : string(parts))
        prefix=native_window ? "step" : "trial"
        steps=native_window ? countlines(joinpath(dir,"steps.csv"))-1 : parts
        @assert steps>=parts>0
        for seq in 1:steps
            step=prev.step+1
            tr,c=Titan.load_checkpoint(joinpath(dir,"tr-only-$step.h5"))
            last,d=Titan.load_checkpoint(joinpath(dir,"$prefix-$step.h5"))
            @assert c==d==cfg && prev.r==tr.r==last.r && last.step==step
            @assert _clock(last)==Titan.State.clock_after(_clock(prev)...,last.dt)
            visit(cfg,bc,L,prev,tr,last,parts,seq)
            prev=last
        end
        @assert _clock(prev)==_clock(target)
        control && parts==1 && @assert isequal(prev,target)
    end
    verify_cloud_inputs(root,pin,window)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    if first(ARGS)=="--window"
        _,lit,root,dir,path,start,stop=ARGS
        window_background(lit,root,dir,path,parse(Int,start),parse(Int,stop))
        exit()
    end
    control=first(ARGS)=="--run98"
    control && popfirst!(ARGS)
    step=control && length(ARGS)==4 ? parse(Int,pop!(ARGS)) : 790
    background(ARGS...;control,step)
end
