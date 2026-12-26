# Save only accepted TR-BDF2 substeps for offline energy accounting.
include("refine_cloud_step.jl")

function capture_ledger(out,before,stage,st,cfg,bc,L,info,lines,res,ledger)
    stem = joinpath(out,"$(info.bins)-$(info.bin)")
    # Intermediate TR states have no accepted clock. Never use for restart.
    for (label,state) in (("start",before),("tr-only",stage),("end",st))
        save_checkpoint(stem*"-$label.h5",state,cfg)
    end
    for (point,rows) in (("mid",lines.midpoint_rows),("end",lines.endpoint_rows))
        open(stem*"-$point.f64","w") do io
            write(io,rows)
        end
    end
    Experiment.append_row(joinpath(out,"ledger.csv"),
        (;info.step,info.bins,info.bin,res.dt_used,res.h2.held_erg,res.h2.escaped_erg,
          ledger.dE_tot,ledger.flux_work,ledger.src_net,ledger.imbalance))
end

function capture_intervals(lit,root,out,steps...)
    ids = parse.(Int,collect(steps))
    isempty(ids) || all(==(1),diff(ids)) || error("Expected consecutive steps")
    tables = replay_tables(lit,root)
    mkdir(out)
    schedule = isempty(ids) ? ((488,[1,4]),(530,[1])) : [(i,[1]) for i in ids]
    previous_interval = nothing
    for (step,bins) in schedule
        folder = joinpath(out,string(step))
        observe = (args...)->capture_ledger(folder,args...)
        refine_cloud_step(tables,root,folder,step,bins;observe,previous_interval)
        isempty(ids) || (previous_interval = folder)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && capture_intervals(ARGS...)
