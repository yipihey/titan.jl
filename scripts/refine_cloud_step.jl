# Julia project must point to the solver that made the managed run.
# Run a single coupled step from disk, then subdivide its physical interval.
# --convection also reconstructs heat transport at both TR-BDF2 quadrature
# points. These are evaluations of accepted states outside the timed solve.
include("experiment.jl")
using Titan
using Titan.EnergyLedger: check_trbdf2_energy
using Titan.Trbdf2: H2Coupling, advance_step!, check_h2_mode, _line_snapshot,
                    combine_bdf2_old, GAMMA, B_BDF, C2
using Titan.Residuals: build_old_stage
using Titan.MeshMotion: face_area
using Titan.NewtonKrylov: NKWorkspace
using Titan.PrimordialNet: I_H2
using Printf: @sprintf

# Only the convection block is needed. It depends on the stage gas and
# radiation state but not on the line source in the energy row. Reuse the
# solver's pre-transfer diagnostic pass without refreshing any line cache.
function convection_stage(st,old,cfg,bc,L,dt,θ)
    sink = _line_snapshot(st,old,cfg,bc,L,dt,θ,nothing)
    j = 2  # first interior face, with zero flux at the regular centre
    w = θ*st.w[j] + (1-θ)*old.w[j]
    r = θ*st.r[j] + (1-θ)*old.r[j]
    flux = sink[:F_conv][j]
    loss = sink[:a_if][j] == 0 ? missing : 2*sink[:U_if][j]*w/sink[:a_if][j]
    (;sup=sink[:sup_if][j],loss,w,flux,heating=-face_area(r,true)*flux)
end

function convection_budget(before,stage,after,cfg,bc,L,dt)
    old_n = build_old_stage(before,cfg)
    old_s = combine_bdf2_old(before,stage,cfg;bc,old_n)
    old_s === nothing && error("Cannot reconstruct an accepted BDF2 stage")
    tr = convection_stage(stage,old_n,cfg,bc,L,GAMMA*dt,0.5)
    endpt = convection_stage(after,old_s,cfg,bc,L,C2*dt,1.0)
    # BDF2 extrapolates the first stage increment by (1+B_BDF).
    heat = dt*(GAMMA*(1+B_BDF)*tr.heating + C2*endpt.heating)
    isfinite(heat) || error("Nonfinite convective heat")
    (;tr_sup=tr.sup,tr_loss=tr.loss,tr_w=tr.w,tr_flux=tr.flux,tr_power=tr.heating,
      end_sup=endpt.sup,end_loss=endpt.loss,end_w=endpt.w,end_flux=endpt.flux,
      end_power=endpt.heating,convective_heat_erg=heat)
end

function refine_cloud_step(tables,dir,out,step,bins;convection=false)
    first(bins)==1 && all(>(0),diff(bins)) || error("Start with one interval, then increase")
    latest,cfg,bc = Experiment.restore(dir;exact_runtime=true)
    0 < step <= latest.step || error("Step not published")
    paths = [joinpath(dir,"ck",@sprintf("ck_%09d.h5",i)) for i in (step-1,step)]
    hashes = Experiment.digest.(paths)
    initial,a = load_checkpoint(paths[1])
    expected,b = load_checkpoint(paths[2])
    a == cfg == b && initial.step == step-1 && expected.step == step &&
        initial.time < expected.time && initial.r == expected.r || error("Invalid reference interval")
    L = Experiment.check_layout(initial,cfg)
    if convection
        cfg.convection.enabled && L.iw > 0 && initial.nz > 1 && cfg.mesh.regular_centre &&
            initial.r[1] == expected.r[1] == 0 || error("Expected a regular convective cloud")
    end
    mkdir(out)
    previous = nothing
    for n in bins
        st,stage = copy(initial),copy(initial)
        nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines = H2Coupling(tables,st.nz)
        check_h2_mode(st,cfg,lines)
        escape = imbalance = 0.0
        for i in 1:n
            target = i == n ? expected.time : initial.time + (expected.time-initial.time)*(i/n)
            st.time < target || error("Unresolvable output time")
            while st.time < target
                before,gm = copy(st),nk.gmres_total
                cap = n==1 ? Inf : Experiment.target_cap(st.time,target,st.dt_next,cfg.solver.dt_min)
                elapsed = @timed advance_step!(st,nk,cfg,bc,L;lines,dt_cap=cap,st_g_out=stage)
                res = elapsed.value
                info = (;step,bins=n,bin=i,from_s=before.time,target_s=target,time_s=st.time,
                        res.dt_used,res.mode,res.niters,gmres=nk.gmres_total-gm,
                        wall_s=elapsed.time,allocated_bytes=elapsed.bytes)
                if !(res.ok && res.mode==:trbdf2 && before.time < st.time <= target)
                    Experiment.append_row(joinpath(out,"incomplete.csv"),info)
                    error("Cannot compare this interval using TR-BDF2 only: $info")
                end
                ledger = check_trbdf2_energy(before,stage,st,cfg,bc,res.dt_used;h2=res.h2)
                if convection
                    budget = convection_budget(before,stage,st,cfg,bc,L,res.dt_used)
                    Experiment.append_row(joinpath(out,"convection.csv"),
                        (;step,bins=n,bin=i,from_s=before.time,time_s=st.time,res.dt_used,budget...))
                end
                escape += res.h2.escaped_erg
                imbalance += ledger.imbalance
                Experiment.append_row(joinpath(out,"substeps.csv"),
                    (;info...,res.err_est,T=st.T[1],rho=st.rho[1],escaped_erg=res.h2.escaped_erg,
                      ledger.imbalance,ledger.flux_work,ledger.src_net,ledger.dE_tot))
            end
        end
        hashes == Experiment.digest.(paths) || error("Reference files changed")
        st.time == expected.time && st.r == expected.r || error("Unmatched endpoint")
        n==1 && !isequal(st,expected) && error("Original step did not reproduce from disk")
        save_checkpoint(joinpath(out,"bins-$n.h5"),st,cfg)
        base = previous === nothing ? expected : previous.st
        rel(x,y) = maximum(abs,(x .- y)./y)
        row = (;step,bins=n,accepted=st.step-initial.step,time_s=st.time,
               rho=st.rho[1],T=st.T[1],xH2=st.x_chem[I_H2,1],escaped_erg=escape,
               imbalance_erg=imbalance,delta_rho_max=rel(st.rho,base.rho),
               delta_T_max=rel(st.T,base.T),delta_xH2_max=maximum(abs,st.x_chem[I_H2,:]-base.x_chem[I_H2,:]),
               delta_escape_erg=previous === nothing ? missing : escape-previous.escape)
        Experiment.append_row(joinpath(out,"resolution.csv"),row)
        println(row)
        flush(stdout)
        previous = (;st,escape)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    convection = !isempty(ARGS) && last(ARGS) == "--convection"
    convection && pop!(ARGS)
    length(ARGS)>=5 || error("Expected TABLES RUN NEW_OUT STEP 1 [2 4 ...] [--convection]")
    refine_cloud_step(Experiment.H2Inputs.load(ARGS[1]),ARGS[2],ARGS[3],parse(Int,ARGS[4]),parse.(Int,ARGS[5:end]);convection)
end
