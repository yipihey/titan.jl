# Observe rejected Newton attempts using the production kernels in a fresh process.
include("precision_newton.jl")
include("../scripts/cloud_newton_trace.jl")

function retry_row(st,nk,L,dt,theta,it,scale,w,trueres,reuse)
    solve_number[]=calls[]
    band_rows(nk,L,dt,theta,it,scale,w,trueres,reuse)
    row=last(starts)
    k=min(row.zone,st.nz)
    Experiment.append_row(tracefile[],(;step=st.step+1,row...,T=st.T[k],rho=st.rho[k],
        H2=st.x_chem[I_H2,k],u=st.u[row.zone],w=st.w[row.zone]))
end

function install_retry()
    file,body=pinned_method(joinpath(pkgdir(Titan),"src/solver/NewtonKrylov.jl"),"newton_solve!";
        supported=("466c42830a419370b1b5ddf352e0240889c6231e0deb300011c2aad62addeecb",))
    body=trace(body;observer="retry_row")
    body=replace(body,"Main.retry_row(nk,"=>"Main.retry_row(st,nk,")
    marker="if _cauchy_decreases(merit0,merit1,-1e-4 * α * tc * slope)"
    @assert count(marker,body)==1
    body=replace(body,marker=>"Main.observe_cauchy(st,st_try,nk,it,α,tc,slope,merit0,merit1,true)\n"*marker)
    Base.include_string(Titan.NewtonKrylov,linear_observers(body),file)
    install_checks(;observe_trials=true,
        coupling_hash="ee5b4f13866ec676b6312505081ace0dd093a1442cf64f1c78df9bd9da0996c7")
end

function replay_retry(lit,root,out,first,last)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1 && first<last
    manifest=joinpath(root,"pin","prefix.sha256")
    state,cfg,bc=verified_replay_context(root,manifest,first:last)
    goals=[_clock(archived_cloud_state(root,cfg,k)) for k in first+1:last]
    st=archived_cloud_state(root,cfg,first)
    L=Experiment.check_layout(st,cfg)
    mkdir(out)
    tracefile[]=joinpath(out,"rows.csv")
    Experiment.append_row(joinpath(out,"layout.csv"),(;L.neqn,L.it,L.id,L.iu,L.iw,
        E1=idx_E(L,1),F1=idx_F(L,1),E6=idx_E(L,6),F6=idx_F(L,6),L.ix0,L.iy0,
        cfg.solver.newton_tol,cfg.solver.newton_max_iter))
    advance_window(lit,root,out,st,cfg,bc,goals,_->true;allow_be=true,record_thermal=true)
    @assert isequal(st,state) && calls[]==length(endings)>0
    for (name,table) in (("returns",endings),("closures",closures)), row in table
        Experiment.append_row(joinpath(out,name*".csv"),row)
    end
    verify_cloud_inputs(root,manifest,first:last)
end

install_retry()
Base.invokelatest(replay_retry,ARGS[1:3]...,parse.(Int,ARGS[4:5])...)
