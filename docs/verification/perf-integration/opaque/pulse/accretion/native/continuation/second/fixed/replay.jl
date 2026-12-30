# Offline prescribed proposals. Use the same native solver in both modes.
using Titan, Printf
using Titan.Trbdf2: H2Coupling
using Titan.EnergyLedger: check_trbdf2_energy
using Titan.ExplorerFrame: explorer_frame
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include(joinpath(pkgdir(Titan),"scripts","replay_tables.jl"))

function replay(root,lit,out,mode)
    @assert mode in ("full","screen")
    @assert Threads.nthreads()==Experiment.BLAS.get_num_threads()==1
    ck(i)=joinpath(root,"ck",@sprintf("ck_%09d.h5",i))
    @assert Experiment.digest(ck(6162))=="b579091b9c78728177d552c2fc48e0a73fc06694392c54fc4c1ee91cdfeb9f91"
    @assert Experiment.digest(joinpath(root,"boundary.toml"))=="0d9e66f2955b3e83e5295dae60440ca19164aef7201ddc50b7ecae684df9d046"
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    st,base=load_checkpoint(ck(6162))
    @assert st.step==6162 && !base.solver.h2_opaque_core
    opts=Titan.Config.config_to_dict(base)
    mode=="screen" && (opts["solver"]["h2_opaque_core"]=true)
    cfg=Titan.Config.config_from_dict(opts)
    @assert Titan.Config.config_to_dict(cfg)==opts
    tables=replay_tables(lit,cfg)
    lines=H2Coupling(tables,st.nz)
    L=Experiment.check_layout(st,cfg)
    nk=NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    stage=copy(st)
    mkdir(out)
    # Verify endpoint populations by the production frame path before advancing.
    explorer_frame(st,cfg;bc,L,lines)
    for i in 6163:6195
        reference,c=load_checkpoint(ck(i))
        @assert c==base && reference.step==i && st.step==i-1
        # Consume only the recorded duration, never another trajectory's state.
        dt=reference.dt
        proposal=st.dt_next
        st.dt_next=dt
        before=copy(st)
        nt,gm=lines.transfers,nk.gmres_total
        tm=@timed advance_step!(st,nk,cfg,bc,L;lines,st_g_out=stage,dt_cap=dt)
        r=tm.value
        @assert r.ok && r.mode===:trbdf2 && st.step==i && r.dt_used==dt
        @assert (st.time,st.time_lo)==(reference.time,reference.time_lo)
        @assert st.ctrl.n_reject_err==before.ctrl.n_reject_err
        @assert st.ctrl.n_reject_newton==before.ctrl.n_reject_newton
        closure=maximum(max(b.relative,b.thermal) for b in (lines.midpoint,lines.endpoint))
        @assert closure<=cfg.solver.h2_coupling_tol
        budget=check_trbdf2_energy(before,stage,st,cfg,bc,dt;h2=r.h2)
        row=(;mode,step=i,st.time,st.time_lo,proposal,dt,r.err_est,r.niters,
             gmres=nk.gmres_total-gm,transfers=lines.transfers-nt,closure,
             budget.imbalance,wall_s=tm.time,bytes=tm.bytes,gc_s=tm.gctime,
             reference_sha256=Experiment.digest(ck(i)))
        save_checkpoint(joinpath(out,"step-$i.h5"),st,cfg)
        Experiment.append_row(joinpath(out,"steps.csv"),row)
    end
end
replay(ARGS...)
