# Repeat individual accepted durations on each side of the mechanical
# change. Always restart from the original archive. Never chain probes.
include("../../../../scripts/refine_cloud_step.jl")
include("../../../../scripts/verified_cloud.jl")
include("stage.jl")

function replay(lit,fine,dense,pin57,out)
    mkdir(out)
    for (label,root,pin,steps) in (
            ("fine",fine,"docs/verification/z19-density/ir-response/fine/prefix.sha256",[69,75,93]),
            ("dense",dense,pin57,[240,280]))
        inputs = sort!(unique(vcat(steps.-1,steps)))
        verify_cloud_inputs(root,pin,inputs)
        tables = replay_tables(lit,root)
        for k in steps
            println("Probing $label step $k")
            flush(stdout)
            dst = joinpath(out,"$label-$k")
            # Save the transient state to check the actual exchange in
            # each stage. It is unsuitable for continuing a calculation.
            observe = (args...) -> inspect_power(dst,args...)
            refine_cloud_step(tables,root,dst,k,[1];sensitivity_limit=1,
                              radiation=true,save_stage=true,observe)
            a,c = load_checkpoint(joinpath(dst,"bins-1.h5"))
            b,d = load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",k)))
            a.step==b.step==k && c==d && _clock(a)==_clock(b) ||
                error("Expected a single accepted interval")
        end
        verify_cloud_inputs(root,pin,inputs)
    end
end
replay(ARGS...)
