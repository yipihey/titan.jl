# Carry each refinement across consecutive archived free steps without resetting the state.
include("ledger_capture.jl")

function graded_reversal(lit,root,out,first_step,last_step; capture=false)
    first_step < last_step || error("Need at least two intervals")
    tables = replay_tables(lit,root)
    mkdir(out)
    function record(before,stage,st,cfg,bc,L,info,lines,res,ledger)
        closure = maximum(max(b.relative,b.thermal) for b in (lines.midpoint,lines.endpoint))
        closure <= cfg.solver.h2_coupling_tol || error("Line closure failed")
        row = (;info...,start_rho=before.rho[1],rho=st.rho[1],T=st.T[1],u=st.u[2],
               xH2=st.x_chem[I_H2,1],res.err_est,closure,ledger.imbalance,ledger.dE_tot)
        Experiment.append_row(joinpath(out,"steps.csv"),row)
        if capture
            folder = joinpath(out,string(info.step))
            ispath(joinpath(folder,"$(info.bins)-$(info.bin)-start.h5")) &&
                error("Ledger requires exactly one accepted advance per bin")
            capture_ledger(folder,before,stage,st,cfg,bc,L,info,lines,res,ledger)
        end
    end
    previous_interval = nothing
    for k in first_step:last_step
        path = joinpath(out,string(k))
        refine_cloud_step(tables,root,path,k,[1,2,4];observe=record,previous_interval)
        previous_interval = path
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    capture = length(ARGS)==6 && ARGS[6]=="--ledger"
    length(ARGS)==5 || capture || error("Expected TABLES RUN OUT FIRST LAST [--ledger]")
    graded_reversal(ARGS[1:3]...,parse(Int,ARGS[4]),parse(Int,ARGS[5]);capture)
end
