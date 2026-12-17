# A population guess may accelerate ALI without changing the gas or the
# transport quadrature. Measure every final diagnostic at a fixed endpoint.
using Titan
using Titan.Trbdf2: _line_snapshot, _transfer_inputs, _line_continuum
using Titan.H2Lines: H2ALIWorkspace, solve_h2_ali!
using LinearAlgebra: BLAS
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("../scripts/replay_tables.jl")
include("../scripts/verified_cloud.jl")
include("line_guess.jl")

function check(lit,root,out,numbers...)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    mkdir(out)
    cfg = Titan.load_config(joinpath(root,"config.toml"))
    tables = replay_tables(lit,cfg)
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    state(i) = archived_cloud_state(root,cfg,i)
    for step in parse.(Int,numbers)
        st,prev = state(step),state(step-1)
        @assert st.r==prev.r && st.time>=prev.time
        old = build_old_stage(st,cfg;ir_snapshot=true)
        sink = _line_snapshot(st,old,cfg,bc,EqLayout(cfg),st.dt_next,1.,nothing)
        x = _transfer_inputs(sink,cfg,bc)
        spectrum = _line_continuum(x,tables.model.transitions)
        ref = H2ALIWorkspace(st.nz,tables.model)
        before = _line_snapshot(prev,build_old_stage(prev,cfg;ir_snapshot=true),cfg,bc,
                                EqLayout(cfg),prev.dt_next,1.,nothing)
        prior = Titan.Trbdf2._transfer!(Titan.Trbdf2.H2Coupling(tables,prev.nz),before,cfg,bc)
        for mode in (:lte,:previous,:saved,:thin,:local)
            ws = mode===:lte ? ref : H2ALIWorkspace(st.nz,tables.model)
            cost = @timed begin
                if mode===:thin
                    thin_guess!(ws,tables,x)
                elseif mode===:local
                    local_guess!(ws,x,prior)
                elseif mode!==:lte
                    copyto!(ws.pops,mode===:saved ? st.h2_pops : prev.h2_pops)
                end
                solve_h2_ali!(ws,x.r,x.T,x.n...,spectrum;u=x.u,T_cmb=x.T_cmb,
                              tables,tol=1e-12,warm_start=mode!==:lte)
            end
            stats = cost.value
            @assert stats.converged
            mode===:lte && @assert isequal(ref.pops,st.h2_pops)
            row = (;step,mode,central_K=st.T[1],stats.niters,stats.max_dp,stats.bins,stats.rays,
                   formal=stats.niters+1,escaped=ws.luminosity[end],cost.time,cost.compile_time,cost.bytes)
            Experiment.append_row(joinpath(out,"work.csv"),row)
            for field in (:pops,:Jbar,:Lstar,:β_eff,:J_eff,:Λ_net,:Λ_coll,:Λ_cont,:luminosity)
                a,b = getproperty(ref,field),getproperty(ws,field)
                delta = maximum(abs,b.-a)
                peak = maximum(abs,a)
                @assert isfinite(peak) && isfinite(delta)
                Experiment.append_row(joinpath(out,"fields.csv"),
                    (;step,mode,field,peak,delta,identical=isequal(a,b)))
            end
            println(row)
            flush(stdout)
        end
    end
end
check(ARGS...)
