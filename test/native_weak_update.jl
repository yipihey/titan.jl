# Single-step sensitivity test. Never install this as a production solver.
include("native_retry_trace.jl")
using LinearAlgebra: BLAS
using Titan.Constants: H_PLANCK, EV_ERG, C_LIGHT

const relaxed = Ref(false)
const checks = NamedTuple[]
const physical = first(ARGS)=="--physical"
physical && popfirst!(ARGS)
const changes = NamedTuple[]

function measure_energy(st,trial)
    change,k = findmax(1:st.nz) do j
        a,b = st.E[3,j],trial.E[3,j]
        a>0 ? abs(b-a)/a : (b==0 ? 0. : Inf)
    end
    row = last(corrections)
    push!(changes,(;call=calls[],row.it,change,k,before=st.E[3,k],after=trial.E[3,k]))
end

function inspect_update(st,old,cfg,bc,L,dt,theta,u_grid,it)
    relaxed[] || return false
    row = last(corrections)
    tol = cfg.solver.newton_tol
    @assert row.it==it && row.dt==dt && row.theta==theta
    # Only test ordinary, LW-limited corrections. Keep the maximum
    # residual below the Newton tolerance even for the LW equations.
    row.nonlw<=tol<row.lw<=cfg.solver.dterr_rtol || return false
    max(row.residual,row.other)<=tol || return false
    physical && !(last(changes).change <= cfg.solver.dterr_rtol) && return false
    edges = cfg.radiation.edges_ev
    width = (edges[3]-edges[2])*EV_ERG/H_PLANCK
    direct = 1.38e-12*C_LIGHT*dt*maximum(@view st.E[3,:])/(4π*1e-21*width)
    0<=direct<=tol || return false
    sink = Titan.Trbdf2._line_snapshot(st,old,cfg,bc,L,dt,theta,u_grid)
    gas = stage_gas(st,sink,L,cfg,dt)
    ok = isfinite(gas.ratio) && gas.ratio<=cfg.solver.h2_coupling_tol
    push!(checks,(;call=calls[],it,dt,theta,row.lw,row.nonlw,row.residual,row.other,
                   direct,gas.ratio,gas.node,ok))
    ok
end

function weak_update(body)
    src = trace(body)
    if physical
        marker = "copyto!(st, st_try)"
        @assert count(marker,src)==4
        src = replace(src,marker=>"Main.measure_energy(st,st_try)\n"*marker)
    end
    gate = "step_conv = (!is_rescue_step && dmax_acc <= tol)"
    @assert count(gate,src)==1
    replace(src,gate=>gate*" || (!is_rescue_step && Main.inspect_update(st,old,cfg,bc,L,dt,θ,u_grid_prescribed,it))")
end

function pair(root,lit,out,step)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    physical || mkdir(out)
    for mode in (physical ? ("physical",) : ("control","weak"))
        relaxed[]=mode!="control"
        calls[]=0
        foreach(empty!,(history,corrections,starts,endings,checks,changes))
        @assert isempty(peaks) && isempty(radiation)
        dir = joinpath(out,mode)
        execute(root,lit,dir,step)
        for row in changes
            Experiment.append_row(joinpath(dir,"changes.csv"),row)
        end
        for row in checks
            Experiment.append_row(joinpath(dir,"checks.csv"),row)
        end
    end
end

install_observer(ARGS[1];transform=weak_update)
Base.invokelatest(pair,ARGS...)
