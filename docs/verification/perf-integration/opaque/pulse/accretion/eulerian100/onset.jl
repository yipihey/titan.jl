# Refine the step before the IR pulse. Use the native 9dabf9be solver.
using Titan, Titan.Trbdf2, Titan.NewtonKrylov
using Titan.EnergyLedger: check_trbdf2_energy
using Titan.ExplorerFrame: explorer_frame
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include(joinpath(pkgdir(Titan),"scripts","replay_tables.jl"))

function replay(root,lit,out,partitions...)
    @assert Threads.nthreads()==Experiment.BLAS.get_num_threads()==1
    file=joinpath(root,"ck","ck_000007213.h5")
    bd=joinpath(root,"boundary.toml")
    @assert Experiment.digest(file)=="c8ddd70e1c4e4aba63839a7b132e85a6e364ee1f8a307911320617412d7b1e4a"
    @assert Experiment.digest(bd)=="0d9e66f2955b3e83e5295dae60440ca19164aef7201ddc50b7ecae684df9d046"
    bc=Experiment.read_boundary(bd)
    initial,base=load_checkpoint(file)
    @assert initial.step==7213 && base.solver.h2_opaque_core && base.hydro.compatible_gravity_work
    tables=replay_tables(lit,base)
    mkdir(out)
    cfg=base
    for n in (isempty(partitions) ? (2,4) : parse.(Int,partitions))
        @assert n>0
        st=copy(initial)
        L=Experiment.check_layout(st,cfg)
        nk=NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines=H2Coupling(tables,st.nz)
        explorer_frame(st,cfg;bc,L,lines)
        stage=copy(st)
        for i in 1:n+1
            dt=i<=n ? 5182.14917544759/n : 2.5222503537796226
            prev=copy(st)
            error_log=NamedTuple[]
            midpoint_log=NamedTuple[]
            tm=@timed advance_step!(st,nk,cfg,bc,L;lines,st_g_out=stage,dt_cap=dt,error_log,midpoint_log)
            r=tm.value
            for (name,log) in (("errors",error_log),("midpoints",midpoint_log))
                for (j,check) in enumerate(log)
                    Experiment.append_row(joinpath(out,name*".csv"),(;n,i,j,check...))
                end
            end
            if !(r.ok && r.mode===:trbdf2 && r.dt_used==dt)
                println("Fixed partition unavailable ",(;n,i,dt,r.ok,r.dt_used))
                flush(stdout)
                break
            end
            ledger=check_trbdf2_energy(prev,stage,st,cfg,bc,dt;h2=r.h2)
            closure=maximum(max(b.relative,b.thermal) for b in (lines.midpoint,lines.endpoint))
            @assert closure<=cfg.solver.h2_coupling_tol
            row=(;n,i,dt,st.time,st.time_lo,r.err_est,r.niters,closure,
                  T133=st.T[133],dT133=st.T[133]-initial.T[133],E131=st.E[1,131],
                  E133=st.E[1,133],E130=st.E[1,130],
                  L130=4π*st.r[131]^2*st.F[1,131]/3.828e33,ledger.imbalance,wall_s=tm.time,bytes=tm.bytes)
            Experiment.append_row(joinpath(out,"steps.csv"),row)
            println(row);flush(stdout)
            if i>=n
                path=joinpath(out,"n$n-$i.h5")
                save_checkpoint(path,st,cfg)
                a,b=load_checkpoint(path)
                @assert isequal(a,st) && b==cfg
            end
        end
    end
end
replay(ARGS...)
