# Diagnostic only. Never write to the Run 110 input directory.
include(abspath("scripts/graded_line_interval.jl"))
using Titan.Residuals: _face_tie,idx_F
using Titan.Constants: C_LIGHT,L_SUN

function probe(st,cfg,bc,L,out)
    old = build_old_stage(st,cfg;ir_snapshot=true)
    sink = _line_snapshot(st,old,cfg,bc,L,st.dt_next,1.,nothing)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    @assert st.E==w.Eθ && st.F==w.Fθ && st.r==w.rθ
    for j in 2:st.nz
        wt = _face_tie(w,2,j,cfg.radiation)
        h = w.h_edd[2,j]
        power = w.Aθ[j]*st.F[2,j]/L_SUN
        row = sink[:residual][(j-1)*L.neqn+idx_F(L,2)]*C_LIGHT/L_SUN
        Experiment.append_row(joinpath(out,"faces.csv"),(;step=st.step,shell=j-1,
            r=st.r[j],T=st.T[j-1],E=st.E[2,j-1],u=st.u[j],h,wt,power,row))
    end
end

function prepare_start(lit,root,out)
    @assert Threads.nthreads()==Experiment.BLAS.get_num_threads()==1
    ck = joinpath(root,"ck","ck_000003629.h5")
    @assert Experiment.digest(ck)=="ec841204c5728d6e9e3c65db184d6c60410e95caafbfe03c78cd888bfeece3e9"
    (;bc,cfg) = Experiment.restore(root)
    st,c = load_checkpoint(ck)
    @assert st.step==3629 && cfg==c && cfg.radiation.edges_ev[1:2]==[0.7551,11.2]
    tables = replay_tables(lit,cfg)
    L = Experiment.check_layout(st,cfg)
    mkdir(out)
    probe(st,cfg,bc,L,out)
    @assert isequal(st,first(load_checkpoint(ck)))
    println("Verified unmodified initial state")
    flush(stdout)
    return (;st,cfg,bc,L,tables,out)
end

# Preserve failed attempts even if a wall budget interrupts the next stage.
struct ReplayLog
    file::String
end
function Base.push!(log::ReplayLog,record::NamedTuple)
    Experiment.append_row(log.file,record)
    log
end

function advance_start(st,cfg,bc,L,tables,out,dt_cap)
    lines = H2Coupling(tables,st.nz)
    check_h2_mode(st,cfg,lines)
    nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    stage = copy(st)
    before = copy(st)
    log(name) = ReplayLog(joinpath(out,name*".csv"))
    r = advance_step!(st,nk,cfg,bc,L;lines,st_g_out=stage,dt_cap,
                      stage_log=log("stages"),error_log=log("errors"),midpoint_log=log("midpoints"))
    Experiment.append_row(joinpath(out,"step.csv"),(;r.ok,r.mode,r.dt_used,r.niters,r.err_est,
        reject_newton=st.ctrl.n_reject_newton-before.ctrl.n_reject_newton,
        reject_error=st.ctrl.n_reject_err-before.ctrl.n_reject_err,lines.transfers))
    @assert r.ok && r.mode===:trbdf2
    ledger = check_trbdf2_energy(before,stage,st,cfg,bc,r.dt_used;h2=r.h2)
    Experiment.append_row(joinpath(out,"budget.csv"),(;ledger.imbalance,r.h2.held_erg,r.h2.escaped_erg))
    save_checkpoint(joinpath(out,"step.h5"),st,cfg)
    @assert isequal(st,first(load_checkpoint(joinpath(out,"step.h5"))))
    probe(st,cfg,bc,L,out)
end

length(ARGS) in (3,4) || error("expected LIT RUN110 OUTPUT [probe|dt_cap_s]")
input = prepare_start(ARGS[1:3]...)
if length(ARGS)==3
    advance_start(input...,Inf)
elseif ARGS[4]!="probe"
    cap = parse(Float64,ARGS[4])
    @assert isfinite(cap) && cap>0
    advance_start(input...,cap)
end
