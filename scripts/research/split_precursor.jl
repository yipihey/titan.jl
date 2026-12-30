# Isolated work split experiment on the 9dabf9be checkpoint.
using Titan, Titan.Trbdf2, Titan.NewtonKrylov
using Titan.EnergyLedger: check_trbdf2_energy
using Titan.ExplorerFrame: explorer_frame
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include(joinpath(pkgdir(Titan),"scripts","replay_tables.jl"))

function replay(root,lit,out)
    @assert Threads.nthreads()==Experiment.BLAS.get_num_threads()==1
    file=joinpath(root,"ck","ck_000007214.h5")
    bd=joinpath(root,"boundary.toml")
    @assert Experiment.digest(file)=="b30204bf52ebe0dde2e4c2ad0191db4008992bd364d10d12bffe545c9db5be64"
    @assert Experiment.digest(bd)=="0d9e66f2955b3e83e5295dae60440ca19164aef7201ddc50b7ecae684df9d046"
    bc=Experiment.read_boundary(bd)
    initial,base=load_checkpoint(file)
    @assert initial.step==7214 && base.solver.h2_opaque_core && base.hydro.compatible_gravity_work
    tables=replay_tables(lit,base)
    mkdir(out)
    @assert !haskey(Titan.Config.config_to_dict(base)["hydro"],"split_gravity_work")
    for n in (1,2)
        st=copy(initial)
        opts=Titan.Config.config_to_dict(base)
        opts["hydro"]["split_gravity_work"]=true
        cfg=Titan.Config.config_from_dict(opts)
        @assert Titan.Config.config_to_dict(cfg)==opts
        L=Experiment.check_layout(st,cfg)
        nk=NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines=H2Coupling(tables,st.nz)
        explorer_frame(st,cfg;bc,L,lines)
        stage=copy(st)
        dt=2.5222503537796226/n
        for i in 1:n
            prev=copy(st)
            tm=@timed advance_step!(st,nk,cfg,bc,L;lines,st_g_out=stage,dt_cap=dt)
            r=tm.value
            @assert r.ok && r.mode===:trbdf2 && r.dt_used==dt
            ledger=check_trbdf2_energy(prev,stage,st,cfg,bc,dt;h2=r.h2)
            closure=maximum(max(b.relative,b.thermal) for b in (lines.midpoint,lines.endpoint))
            @assert closure<=cfg.solver.h2_coupling_tol
            row=(;n,i,dt,st.time,st.time_lo,r.err_est,r.niters,closure,
                  T133=st.T[133],dT133=st.T[133]-initial.T[133],E131=st.E[1,131],
                  E133=st.E[1,133],ledger.imbalance,wall_s=tm.time,bytes=tm.bytes)
            Experiment.append_row(joinpath(out,"steps.csv"),row)
            println(row);flush(stdout)
        end
        path=joinpath(out,"split-$n.h5")
        save_checkpoint(path,st,cfg)
        a,b=load_checkpoint(path)
        @assert isequal(a,st) && b==cfg
    end
end
replay(ARGS...)
