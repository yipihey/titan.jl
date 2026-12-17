# Attribute the work of a recorded step without changing solver decisions.
include("native_cloud_lw.jl")
include("../scripts/replay_tables.jl")
using Titan.Trbdf2: H2Coupling
using LinearAlgebra: BLAS

function observe_limits(lit,out,cases...)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    mkdir(out)
    tables = replay_tables(lit,first(cases))
    for (root,label,number) in Iterators.partition(cases,3)
        empty!(history)
        empty!(corrections)
        i = parse(Int,number)
        load(n) = Titan.load_checkpoint(joinpath(root,"ck","ck_"*lpad(string(n),9,'0')*".h5"))
        st,cfg = load(i-1)
        expected,c = load(i)
        @assert st.step==i-1 && expected.step==i && c==cfg==Titan.load_config(joinpath(root,"config.toml"))
        @assert cfg.microphysics==Titan.load_config(joinpath(first(cases),"config.toml")).microphysics
        for path in ("solver/NewtonKrylov.jl","solver/ErrorControl.jl","solver/NewtonScaling.jl")
            @assert Experiment.digest(joinpath(root,"source","src",path))==Experiment.digest(joinpath(pkgdir(Titan),"src",path))
        end
        bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
        layout = Experiment.check_layout(st,cfg)
        nk = NKWorkspace(layout.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines = H2Coupling(tables,st.nz)
        proposal = st.dt_next
        result = advance_step!(st,nk,cfg,bc,layout;lines)
        @assert result.ok && result.mode==:trbdf2 && isequal(st,expected)
        @assert last(history).dt==st.dt && last(history).emax==result.err_est
        @assert all(r->r.step==i,history)
        for (name,rows) in (("errors",history),("updates",corrections))
            for row in rows
                Experiment.append_row(joinpath(out,name*".csv"),(;label,row...))
            end
        end
        row = (;label,step=i,proposal,dt=st.dt,gmres=nk.gmres_total,tol=cfg.solver.newton_tol,
               updates=length(corrections),emax=result.err_est,
               lw_peak=maximum(r.value for r in history if r.family==:E3))
        Experiment.append_row(joinpath(out,"summary.csv"),row)
        println(row)
        flush(stdout)
    end
end

@assert length(ARGS)>=5 && length(ARGS)%3==2
install_observer(ARGS[3])
Base.invokelatest(observe_limits,ARGS...)
