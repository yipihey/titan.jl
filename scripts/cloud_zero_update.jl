# Verify that preparing the line and gas rows with a zero Newton
# increment preserves each archived state. Record any discrepancies
# without treating these rows as a valid gas energy budget.
include("cloud_energy.jl")
include("verified_cloud.jl")
include("replay_tables.jl")

function zero_update(tables,root,pin,out,steps)
    verify_cloud_inputs(root,pin,steps)
    latest,cfg,bc = Experiment.restore(root)
    replay_tables(tables,cfg)
    L = Experiment.check_layout(latest,cfg)
    mkdir(out)
    for step in steps
        st = archived_cloud_state(root,cfg,step)
        (;old,w,sink) = cloud_snapshot(st,cfg,bc,L)
        w.dmθ==sink[:dm] && w.F_conv==sink[:F_conv] && !haskey(sink,:h2_loss) ||
            error("Mismatched diagnostic source")
        # Re-evaluate the stored-state EOS with only the trial composition.
        # Its column integrals can couple a shell to its exterior.
        probe = copy(st)
        probe.x_chem .= w.xθ
        mapped = build_old_stage(probe,cfg)
        for (key,stored,replayed) in ((:mass,old.dm,w.dmn),(:energy,old.e_int,w.en),
                (:pressure,old.p_gas,w.pθ),(:density,st.rho,w.dθ),(:T,st.T,w.Tθ),
                (:speed,st.w,w.wθ),(:species,st.x_chem,w.xθ),(:radiation,st.E,w.Eθ))
            size(stored)==size(replayed) || error("Mismatched dimensions $key")
            mismatch = findall(stored .!= replayed)
            all(isfinite,stored) && all(isfinite,replayed) || error("Nonfinite $key")
            change = maximum(abs,replayed.-stored)
            Experiment.append_row(joinpath(out,"summary.csv"),(;step,key,count=length(mismatch),change))
            for idx in mismatch
                k = idx isa Int ? idx : idx[2]
                component = idx isa Int ? 1 : idx[1]
                before,after = stored[idx],replayed[idx]
                composition_only = key===:energy ? mapped.e_int[k] :
                    key===:pressure ? mapped.p_gas[k] : before
                Experiment.append_row(joinpath(out,"changes.csv"),
                    (;step,key,k,component,before,after,composition_only,ulps=(after-before)/eps(before)))
            end
        end
    end
    verify_cloud_inputs(root,pin,steps)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    zero_update(ARGS[1:4]...,parse.(Int,ARGS[5:end]))
end
