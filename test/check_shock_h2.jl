# Replay the H₂ continuity equation on the two saved stages of one shell.
# Requires verified cloud_error_trace outputs. The TR file is diagnostic only.
using Titan
using Titan.Trbdf2: _line_snapshot, combine_bdf2_old, GAMMA, C2
using Titan.Residuals: build_old_stage, _resid_ws, idx_x
using Titan.MeshMotion: vanleer_face
using Titan.PrimordialNet: I_H2
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("../scripts/verified_cloud.jl")
include("../scripts/replay_tables.jl")

function evaluate(st,old,cfg,bc,L,dt,theta,k)
    sink = _line_snapshot(st,old,cfg,bc,L,dt,theta,nothing)
    h2_stage_row(st,old,L,dt,theta,k,sink)
end

# Read before any other residual evaluation reuses the same workspace.
function h2_stage_row(st,old,L,dt,theta,k,sink)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    s = I_H2
    x = view(w.xθ,s,:)
    w.rθ==st.r==old.r && st.r[1]==0 && 1<k<st.nz || error("Expected fixed interior shell")
    adv(j) = w.dmdt[j]*vanleer_face(x,w.rθ,w.rcθ,w.ur[j],j,st.nz)
    mix(j) = -w.C_mix[j]*(x[j]-x[j-1])
    mass,fraction = w.dmn[k],w.xn[s,k]
    storage = (mass*fraction-old.dm[k]*old.x_chem[s,k])/dt
    advection = adv(k)-adv(k+1)
    mixing = mix(k)-mix(k+1)
    chemistry = w.dmθ[k]*w.dx_dt[s,k]
    residual = sink[:residual][(k-1)*L.neqn+idx_x(L,s)]
    isfinite(residual) && storage-advection-mixing-chemistry==residual ||
        error("Reconstructed terms differ from the H₂ row")
    (;k,theta,dt,previous_mass=old.dm[k],previous_fraction=old.x_chem[s,k],
      mass,fraction,inflow=w.dmdt[k]-w.dmdt[k+1],advection,mixing,chemistry,residual,
      T=w.Tθ[k],rho=w.dθ[k],inner_cm=w.rθ[k],outer_cm=w.rθ[k+1])
end

function audit(lit,root,pin,trace,out,k,steps)
    ispath(out) && error("Choose a new output")
    inputs = sort!(unique(vcat(steps.-1,steps)))
    verify_cloud_inputs(root,pin,inputs)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    cfg.mesh.mode===:eulerian && cfg.mesh.geometry===:spherical && cfg.convection.enabled ||
        error("Expected Eulerian convection")
    replay_tables(lit,cfg)
    for step in steps
        a = archived_cloud_state(root,cfg,step-1)
        b = archived_cloud_state(root,cfg,step)
        dir = joinpath(trace,string(step))
        tr,c = load_checkpoint(joinpath(dir,"tr-stage-only.h5"))
        isequal((b,cfg),load_checkpoint(joinpath(dir,"bins-1.h5"))) &&
            cfg==c && a.r==tr.r==b.r || error("Different replay")
        L = Experiment.check_layout(a,cfg)
        old = build_old_stage(a,cfg)
        bdf = combine_bdf2_old(a,tr,cfg;bc,old_n=old)
        for args in ((tr,old,GAMMA*b.dt,0.5),(b,bdf,C2*b.dt,1.))
            st,prev,dt,theta = args
            row = evaluate(st,prev,cfg,bc,L,dt,theta,k)
            Experiment.append_row(out,(;step,row...))
        end
    end
    verify_cloud_inputs(root,pin,inputs)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    audit(ARGS[1:5]...,parse(Int,ARGS[6]),parse.(Int,ARGS[7:end]))
end
