# Use the original solver project to replay individual accepted cloud steps.
# The alternative accounting calculation is loaded by path into a private
# module and cannot change the original solver or its checkpoint files.
# julia --project=ORIGINAL scripts/inflow_audit.jl TABLES NEW_DIR RUN TARGET_S STEP [...]
include("h2_interval.jl")
module Candidate
using Titan: Constants, Config, State, MeshMotion, Gravity, TDC, NucNet, Neutrinos,
             Trbdf2, Residuals
include("../src/hydro/EnergyLedger.jl")
end

function audit_steps(tables,out,dir,target,steps)
    final,cfg,bc = Experiment.restore(dir;exact_runtime=true)
    ledger = rows(joinpath(dir,"conservation.csv"))
    checkpoint(step) = load_checkpoint(joinpath(dir,"ck","ck_"*lpad(step,9,'0')*".h5"))
    for i in steps
        0 < i <= final.step || error("Invalid step")
        before,c = checkpoint(i-1)
        expected,d = checkpoint(i)
        c == d == cfg && before.step == i-1 && expected.step == i || error("Checkpoint mismatch")
        st,stage = copy(before),copy(before)
        L = Experiment.check_layout(st,cfg)
        lines = Titan.Trbdf2.H2Coupling(tables,st.nz)
        nk = Titan.NewtonKrylov.NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        res = Titan.Trbdf2.advance_step!(st,nk,cfg,bc,L;lines,dt_cap=target-st.time,st_g_out=stage)
        res.ok && res.mode == :trbdf2 && isequal(st,expected) || error("Replay mismatch at $i")
        args = (before,stage,st,cfg,bc,res.dt_used)
        a = Titan.EnergyLedger.check_trbdf2_energy(args...;h2=res.h2)
        b = Candidate.EnergyLedger.check_trbdf2_energy(args...;h2=res.h2)
        parse(Int,ledger[i]["step"]) == i || error("Missing ledger row")
        for key in (:dE_tot,:flux_work,:src_net,:imbalance)
            getproperty(a,key) == parse(Float64,ledger[i][string(key)]) || error("Ledger mismatch at $i")
        end
        a.dE_tot == b.dE_tot && a.src_net == b.src_net || error("Changed non-boundary terms")
        row = (;run=basename(dir),step=i,t_s=st.time,dt_s=res.dt_used,
               old_erg=a.imbalance,revised_erg=b.imbalance,escaped_erg=res.h2.escaped_erg,
               old_fraction=a.imbalance/res.h2.escaped_erg,revised_fraction=b.imbalance/res.h2.escaped_erg)
        Experiment.append_row(joinpath(out,"replay.csv"),row)
        println(row)
        flush(stdout)
    end
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    audit_steps(Experiment.H2Inputs.load(ARGS[1]),mkdir(ARGS[2]),ARGS[3],
                parse(Float64,ARGS[4]),parse.(Int,ARGS[5:end]))
end
