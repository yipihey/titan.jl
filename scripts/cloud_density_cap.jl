# Isolate the density cap or an explicit growth factor from 5c940226.
# STEP=FACTOR tests a growth cap, with zone zero. Only the next proposed
# timestep changes. Each pair starts at one immutable accepted state.
using Titan
using Titan.Trbdf2: H2Coupling, advance_step!
using Titan.EnergyLedger: check_trbdf2_energy
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("replay_tables.jl")
include("verified_cloud.jl")
include("cloud_refinement.jl")
include("cloud_window_steps.jl")

# Change one proposal only, then let the ordinary controller advance
# to the exact time of an archived endpoint, including all retries.
function growth_window(lit,root,pin,out,start,stop,factor)
    verify_cloud_inputs(root,pin,start,stop)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    s = archived_cloud_state(root,cfg,start)
    goal = _clock(archived_cloud_state(root,cfg,stop))
    mkdir(out)
    advance_window(lit,root,out,s,cfg,bc,[goal],i->false;initial_cap=s.dt*factor)
    verify_cloud_inputs(root,pin,start,stop)
end

function density_cap(a,b)
    a.r == b.r || error("Expected fixed grid")
    cap,zone = Inf,0
    for k in 1:b.nz
        b.rho[k]>=1e-12 && b.rho[k]*(b.r[k+1]-b.r[k])>=20 || continue
        max(a.T[k],b.T[k])>=2800 && min(a.T[k],b.T[k])<=25000 || continue
        b.u[k]>b.u[k+1] && a.rho[k]>0 || continue
        delta = abs(log(b.rho[k]/a.rho[k]))
        delta>0.35 || continue
        candidate = max(0.35*b.dt/delta,0.25*b.dt)
        if candidate<cap
            cap,zone = candidate,k
        end
    end
    cap,zone
end

function compare_density_cap(lit,root,pin,out,steps; factors=Dict{Int,Float64}())
    inputs = sort!(unique(vcat(steps.-1,steps,steps.+1)))
    verify_cloud_inputs(root,pin,inputs)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    cfg.mesh.mode==:eulerian && cfg.radiation.enabled || error("Expected Eulerian radiation")
    rates = replay_tables(lit,root)
    mkdir(out)
    for k in steps
        before = archived_cloud_state(root,cfg,k)
        ref = archived_cloud_state(root,cfg,k+1)
        cap,zone = haskey(factors,k) ? (before.dt*factors[k],0) :
                   density_cap(archived_cloud_state(root,cfg,k-1),before)
        0 < cap < before.dt_next || error("Invalid or nonbinding cap at step $k")
        L = Experiment.check_layout(before,cfg)
        for trial in (false,true)
            st,stage = copy(before),copy(before)
            nk = Titan.NewtonKrylov.NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
            lines = H2Coupling(rates,st.nz)
            dt_cap = trial ? cap : Inf
            res = advance_step!(st,nk,cfg,bc,L;lines,dt_cap,st_g_out=stage)
            res.ok && res.mode==:trbdf2 && st.step==k+1 || error("Expected TR-BDF2")
            trial || isequal(st,ref) || error("Control did not reproduce step $(k+1)")
            b = check_trbdf2_energy(before,stage,st,cfg,bc,res.dt_used;h2=res.h2)
            rad = Experiment.radiation_budget(st,L,lines,res)
            row = (;step=k+1,trial,zone,proposed_s=min(before.dt_next,dt_cap),
                   res.dt_used,st.time,st.time_lo,res.err_est,res.niters,gmres=nk.gmres_total,
                   rejected_error=st.ctrl.n_reject_err-before.ctrl.n_reject_err,
                   rejected_newton=st.ctrl.n_reject_newton-before.ctrl.n_reject_newton,
                   lines.transfers,central_K=st.T[1],central_rho=st.rho[1],b.imbalance,
                   rad.absolute_erg,res.h2.escaped_erg)
            Experiment.append_row(joinpath(out,"steps.csv"),row)
            println(row)
            flush(stdout)
        end
    end
    verify_cloud_inputs(root,pin,inputs)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=5 || error("Expected TABLES RUN PIN NEW_DIR STEP [...]")
    entries = split.(ARGS[5:end],'=';limit=2)
    steps = parse.(Int,first.(entries))
    allunique(steps) || error("Repeated step")
    factors = Dict(k=>parse(Float64,last(e)) for (k,e) in zip(steps,entries) if length(e)==2)
    compare_density_cap(ARGS[1:4]...,steps;factors)
end
