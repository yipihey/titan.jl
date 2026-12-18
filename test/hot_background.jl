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
    function measure(a,tr,b,parts,seq)
        old=build_old_stage(a,cfg)
        mid=combine_bdf2_old(a,tr,cfg;bc,old_n=old)
        for (st,o,dt,θ,weight) in ((tr,old,GAMMA*b.dt,.5,1+B_BDF),(b,mid,C2*b.dt,1.,1.))
            sink=_line_snapshot(st,o,cfg,bc,L,dt,θ,nothing)
            w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
            row=surface_row(sink,w,cfg,bc,L,parts,seq,θ,weight*dt)
            Experiment.append_row(path,row)
            isnothing(observe) || observe(row,sink,w,o.ir,bc,dt,cfg)
        end
    end
    if control
        @assert initial.step==step-1
        target=archived_cloud_state(root,cfg,step)
        b=copy(initial)
        tr=copy(initial)
        nk=NKWorkspace(L.neqn,b.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines=H2Coupling(tables,b.nz)
        res=advance_step!(b,nk,cfg,bc,L;lines,st_g_out=tr)
        @assert res.ok && res.mode==:trbdf2 && isequal(b,target)
        measure(initial,tr,b,1,1)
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
            measure(a,tr,b,parts,seq)
            a=b
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    control=first(ARGS)=="--run98"
    control && popfirst!(ARGS)
    step=control && length(ARGS)==4 ? parse(Int,pop!(ARGS)) : 790
    background(ARGS...;control,step)
end
