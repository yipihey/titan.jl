# Independent single-step probes from Run 110, with the original tolerances.
using Titan, Titan.Trbdf2, Titan.NewtonKrylov
using Titan.EnergyLedger: check_trbdf2_energy
using Titan.ExplorerFrame: explorer_frame
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include(joinpath(pkgdir(Titan),"scripts","replay_tables.jl"))

function probe(root,lit,out)
    @assert Threads.nthreads()==Experiment.BLAS.get_num_threads()==1
    bd=joinpath(root,"boundary.toml")
    @assert Experiment.digest(bd)=="0d9e66f2955b3e83e5295dae60440ca19164aef7201ddc50b7ecae684df9d046"
    bc=Experiment.read_boundary(bd)
    mkdir(out)
    tables=replay_tables(lit,root)
    for (step,sha) in (
        (5309,"5175521ccd21234f03eb2184fcead474c6ae3e92d4a3b2e68999663b9cf5f490"),
        (5319,"816f67c6bbc31a01d0dc5e0ca69e8f69b39754d1011cfa28ee7c12123713f5b0"),
        (5325,"8d11dcc435c4c6a33d8a979d74a5998f779f01904f6a19d463151cb0c38aca51"))
        file=joinpath(root,"ck","ck_"*lpad(string(step),9,'0')*".h5")
        @assert Experiment.digest(file)==sha
        st,cfg=load_checkpoint(file)
        @assert st.step==step && cfg.solver.dterr_rtol==0.0003125
        @assert cfg.hydro.compatible_gravity_work
        L=Experiment.check_layout(st,cfg)
        nk=NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines=H2Coupling(tables,st.nz)
        explorer_frame(st,cfg;bc,L,lines)
        prev,stage=copy(st),copy(st)
        error_log=NamedTuple[]
        println("Starting from ",step); flush(stdout)
        tm=@timed advance_step!(st,nk,cfg,bc,L;lines,st_g_out=stage,error_log)
        r=tm.value
        @assert r.ok && r.mode===:trbdf2 && st.step==step+1
        ledger=check_trbdf2_energy(prev,stage,st,cfg,bc,r.dt_used;h2=r.h2)
        closure=maximum(max(b.relative,b.thermal) for b in (lines.midpoint,lines.endpoint))
        @assert closure<=cfg.solver.h2_coupling_tol
        row=(;step=st.step,dt=r.dt_used,r.err_est,r.niters,closure,ledger.imbalance,
             wall_s=tm.time,bytes=tm.bytes,compile_s=tm.compile_time,T123=st.T[123],
             H2_123=st.x_chem[2,123],E159_IR=st.E[1,159],E160_opt=st.E[2,160])
        Experiment.append_row(joinpath(out,"steps.csv"),row)
        for (label,s) in (("stage",stage),("end",st))
            save_checkpoint(joinpath(out,"$label-$(st.step).h5"),s,cfg)
        end
        # f441d875 uses the old and TR radiation energies only in E curvature.
        # Suppress that term on disposable copies after saving the true stages.
        check=only(error_log)
        @assert check.accepted && check.family===:E
        @assert Titan.Trbdf2.error_peak(prev,stage,st,cfg;dt=r.dt_used).value==check.value
        a,b=copy(prev),copy(stage)
        a.E .= st.E
        b.E .= st.E
        m=Titan.Trbdf2.error_peak(a,b,st,cfg;dt=r.dt_used)
        @assert m.family!==:E && 0<m.value<=check.value
        Experiment.append_row(joinpath(out,"checks.csv"),(;step=st.step,check=1,check...,
            material_family=m.family,material_k=m.k,material_component=m.component,material_value=m.value))
        println(row); flush(stdout)
    end
end
probe(ARGS...)
