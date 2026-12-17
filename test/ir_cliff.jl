# Save each converged pair of stages before the controller accepts or rejects.
include("continuum_trial.jl")
include("exchange_ir_window.jl")
include("../scripts/cloud_error_terms.jl")

const pairs_seen = Tuple{Float64,Titan.SimState,Titan.SimState}[]
function watch_stages()
    path=joinpath(pkgdir(Titan),"src","solver","ErrorControl.jl")
    code=read(path,String)
    @assert Experiment.digest(path)=="bedefb4152c51647b76c2739b2e91a11be1f28a67743d8b10f8d54f33be0742b"
    marker="return emax"
    @assert count(marker,code)==1
    Base.include_string(Titan.Trbdf2,replace(code,marker=>
        "push!(Main.pairs_seen,(dt,copy(st_g),copy(st_1)))\n"*marker),path)
end

function run_cliff(lit,root,out,mode)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    mkdir(out)
    load(i)=Titan.load_checkpoint(joinpath(root,"ck","ck_"*lpad(i,9,'0')*".h5"))
    start,cfg=load(673)
    expected,other=load(674)
    @assert cfg==other==Titan.load_config(joinpath(root,"config.toml"))
    @assert cfg.radiation.matched_ir && start.step==673 && start.nz==101
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    tables=replay_tables(lit,cfg)
    L=Experiment.check_layout(start,cfg)
    nk=NKWorkspace(L.neqn,start.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines=H2Coupling(tables,start.nz)
    s=copy(start)
    res=advance_step!(s,nk,cfg,bc,L;lines)
    @assert res.ok && res.mode===:trbdf2 && last(pairs_seen)[1]==s.dt
    mode=="original" && @assert isequal(s,expected)
    @assert s.E==last(pairs_seen)[3].E && s.ir_history==last(pairs_seen)[3].ir_history
    save_checkpoint(joinpath(out,"accepted.h5"),s,cfg)
    for (i,(_,mid,last)) in enumerate(pairs_seen)
        save_checkpoint(joinpath(out,"mid-$i.h5"),mid,cfg)
        save_checkpoint(joinpath(out,"end-$i.h5"),last,cfg)
    end
    Experiment.append_row(joinpath(out,"radiation.csv"),Experiment.radiation_budget(s,L,lines,res))
    row=(;mode,proposal=start.dt_next,dt=s.dt,error=res.err_est,gmres=nk.gmres_total,
           transfers=lines.transfers,estimates=length(pairs_seen))
    Experiment.append_row(joinpath(out,"work.csv"),row)
    println(row)
    flush(stdout)
    install_error_trace()
    Base.invokelatest(recheck,start,cfg,out,res.err_est)
end

function recheck(start,cfg,out,final)
    for (i,(dt,mid,endpoint)) in enumerate(pairs_seen)
        empty!(history)
        err=Titan.Trbdf2.estimate_error(start,mid,endpoint,cfg;dt)
        @assert (err<=Titan.Trbdf2.TRBDF2_ACCEPT_LIMIT)==(i==length(pairs_seen))
        i==length(pairs_seen) && @assert err==final
        for row in history
            Experiment.append_row(joinpath(out,"errors.csv"),(;attempt=i,row...))
        end
    end
end

mode=last(ARGS)
@assert mode in ("original","recovery","shape","both") && Base.isprecompiled(Base.PkgId(Titan))
mode in ("recovery","both") && install_trial(;ir=true,recovery=true)
mode in ("shape","both") && HistoryTrial.install("shape")
watch_stages()
Base.invokelatest(run_cliff,ARGS...)
