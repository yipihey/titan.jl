# Offline comparison of the seed conditions only. Does not change state.
# julia --project=SOLVER scripts/cloud_waking.jl TABLES RUN PIN OUT LAST
using Titan
using Titan.Trbdf2: GAMMA, _line_snapshot, _step_u_grid
using Titan.Residuals: EqLayout, build_old_stage
using Titan.PrimordialNet: I_HP,I_H2,I_DP,I_HD
using Titan.NucNet: NS as NNUC_NS, I_D
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("replay_tables.jl")
include("verified_cloud.jl")

function inspect_seeds(st,cfg,bc,dt)
    L = EqLayout(cfg)
    cfg.mesh.mode === :eulerian && L.ns==6 && st.nnuc==L.ny==NNUC_NS ||
        error("Expected a six-species, fixed-grid primordial run with nuclear abundances")
    old = build_old_stage(st,cfg)
    grid = _step_u_grid(st,cfg,bc,dt,nothing)
    h = GAMMA*dt
    rows = _line_snapshot(st,old,cfg,bc,L,h,0.5,grid)[:residual]
    # Constants below are the thresholds under test, copied from the
    # respective revisions. Count triggers before any clipping or projection.
    narrow = previous = candidate = tiny = 0
    peak = 0.
    zone = species = 0
    for k in 1:st.nz, s in 1:L.ns
        x = st.x_chem[s,k]
        x <= 1e-16 || continue
        (s==I_H2 || s==I_HD) && st.x_chem[I_HP,k]>0.99 && continue
        (s==I_DP || s==I_HD) && st.Y_nuc[I_D,k]<=1e-12 && continue
        tiny += 1
        R = rows[(k-1)*L.neqn + L.ix0 + s]
        isfinite(R) && old.dm[k] > 1e-30 || error("Invalid chemical row or mass")
        dx = -R/(old.dm[k]/h)
        narrow += x<=1e-100 && dx>1e-16    # archived Run 56
        previous += x<=1e-18 && dx>1e-16   # 2cc0e3e
        candidate += dx>max(1e-16,100x)    # 54c5d2d, x <= 1e-16 above
        if dx > peak
            peak,zone,species = dx,k,s
        end
    end
    (;step=st.step+1,dt,tiny,narrow,previous,candidate,peak,zone,species)
end

function audit_seeds(tables,root,pin,out,last)
    verify_cloud_inputs(root,pin,0,last)
    _,cfg,bc = Experiment.restore(root)
    replay_tables(tables,cfg)
    mkdir(out)
    before = archived_cloud_state(root,cfg,0)
    for step in 1:last
        after = archived_cloud_state(root,cfg,step)
        Titan.State.clock_after(before.time,before.time_lo,after.dt)==(after.time,after.time_lo) ||
            error("Not a free step at $step")
        row = inspect_seeds(before,cfg,bc,after.dt)
        Experiment.append_row(joinpath(out,"seeds.csv"),row)
        before = after
    end
    verify_cloud_inputs(root,pin,0,last)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==5 || error("Expected TABLES RUN PIN OUT LAST")
    audit_seeds(ARGS[1:4]...,parse(Int,ARGS[5]))
end
