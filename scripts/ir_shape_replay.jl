# Process-local method for a numerical sensitivity experiment. Never
# install in a managed run. No trial state is written for restart.
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh Julia process")
include("ir_history_fit.jl")

for (file,digest) in (("hydro/ResidualAssembly.jl","499800c2252ba1e4192ac3282a4a3f8f52e59f83213261e307b2fc275f763a2f"),
                      ("radiation/TimeRays.jl","c90dea676e5752504f6278e2ceeaef4291350a3a89161bbe528a236dc2fe19ee"))
    Experiment.digest(joinpath(pkgdir(Titan),"src",file))==digest || error("Unknown $file")
end

const sweep_kind = Ref(:constant)
const calls = Ref(0)
# Narrow dispatch to transient stages. Both residual and derivative
# evaluations use the same algorithm. Leave angular redistribution,
# velocity work, time integration, rollback and acceptance unchanged.
function Titan.Residuals._ir_advance!(w,stage::Rays.Stage,old,bath,dt,θ,χ::Vector{S},emit,sink) where S
    trial = similar(stage.old,S)
    grid = stage.grid.disk
    out = Rays.field(grid,trial)
    calls[] += 1
    if sweep_kind[]==:fit
        fit_sweep!(out,old,grid,χ,emit,C_LIGHT*θ*dt,0.,bath)
    elseif sweep_kind[]==:shape
        shaped_sweep!(out,old,grid,χ,emit,C_LIGHT*θ*dt,0.,bath)
    else
        Rays.advance!(out,old,grid,χ,emit,C_LIGHT*θ*dt,0.)
    end
    Rays.factors!(view(w.f_edd,1,:),stage.grid,out,bath)
    if sink !== nothing
        sink[:ir_trial] = trial
        sink[:ir_bath] = bath
        sink[:ir_sweep] = out
        sink[:ir_chi] = χ
    end
    out.power_c
end

function replay(lit,root,pin,out,step,methods)
    verify_cloud_inputs(root,pin,[0,step-1,step])
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    tables = replay_tables(lit,cfg)
    start = archived_cloud_state(root,cfg,step-1)
    ref = archived_cloud_state(root,cfg,step)
    bath = archived_cloud_state(root,cfg,0).E[1,1]
    cfg.radiation.transient_ir && cfg.convection.enabled && uses_cia(cfg) &&
        bc.rad_outer==:cmb && latest.step>=step && ref.r==start.r &&
        start.dt_next==ref.dt || error("Expected a free step on the fixed mesh")
    L = Experiment.check_layout(start,cfg)
    g = Rays.disk(start.r)
    mkdir(out)
    for n in (1,2,4), method in methods
        sweep_kind[] = method
        st,stage = copy(start),copy(start)
        nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines = H2Coupling(tables,st.nz)
        check_h2_mode(st,cfg,lines)
        for i in 1:n
            label = (;step,n,method,i)
            goal = Titan.State.clock_after(_clock(st)...,ref.dt/n)
            prev = copy(st)
            gm = nk.gmres_total
            calls[] = 0
            timing = @timed advance_step!(st,nk,cfg,bc,L;lines,dt_cap=ref.dt/n,st_g_out=stage)
            r = timing.value
            r.ok && r.mode==:trbdf2 && _clock(st)==goal && r.dt_used==ref.dt/n &&
                calls[]>0 && st.r==start.r && st.ctrl.n_reject_newton==prev.ctrl.n_reject_newton &&
                st.ctrl.n_reject_err==prev.ctrl.n_reject_err || error("Unmatched trial $label")
            n==1 && method==:constant && !isequal(st,ref) && error("Reference state changed")
            for b in (r.h2.midpoint,r.h2.endpoint)
                max(b.relative,b.thermal)<=cfg.solver.h2_coupling_tol || error("Unclosed H₂ transfer")
            end
            ledger = refinement_energy(prev,stage,st,cfg,bc,r)
            budget = Experiment.radiation_budget(st,L,lines,r)
            rays = Rays.field(g,st.ir_history)
            energy = Rays.moments!(rays,g)
            gap = maximum(k->abs((st.E[1,k]-bath-energy[k])+st.ir_lo[k])/st.E[1,k],1:st.nz)
            lowest = minimum((bath+st.ir_history[j,d])+st.ir_history[j,d+2]
                             for j in axes(st.ir_history,1),d in 1:2)
            lowest>=0 || error("Negative accepted intensity")
            row = (;label...,st.time,st.time_lo,st.dt,r.niters,gmres=nk.gmres_total-gm,
                   r.err_est,sweeps=calls[],T_c=st.T[1],rho_c=st.rho[1],T14=st.T[14],F33=st.F[1,33],
                   E32=st.E[1,32],E33=st.E[1,33],gap,lowest,r.h2.escaped_erg,
                   ledger.imbalance,budget.absolute_erg,budget.signed_erg)
            Experiment.append_row(joinpath(out,"intervals.csv"),row)
            Experiment.append_row(joinpath(out,"cost.csv"),(;label...,wall_s=timing.time,
                compile_s=timing.compile_time,allocated_bytes=timing.bytes,peak_rss_bytes=Sys.maxrss()))
            println(label)
            flush(stdout)
        end
        _clock(st)==_clock(ref) || error("Unmatched endpoint")
        for k in 1:st.nz
            Experiment.append_row(joinpath(out,"fields.csv"),(;step,n,method,k,r=st.r[k+1],
                T=st.T[k],rho=st.rho[k],u=st.u[k+1],w=st.w[k+1],xH2=st.x_chem[I_H2,k],
                E=st.E[1,k],F=st.F[1,k+1],E5=st.E[5,k]))
        end
        verify_cloud_inputs(root,pin,[0,step-1,step])
    end
end
methods_to_run = length(ARGS)==5 ? [:constant,:shape,:fit] : Symbol.(ARGS[6:end])
allunique(methods_to_run) && all(in((:constant,:shape,:fit)),methods_to_run) ||
    error("Unknown or repeated comparison method")
replay(ARGS[1:4]...,parse(Int,ARGS[5]),methods_to_run)
