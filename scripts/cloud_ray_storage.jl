# Compare two existing representations over accepted intervals without
# reconstructing unsaved stages or changing the reported energy ledger.
include("cloud_ledger_rows.jl")

function ray_storage(root,pin,out,first,last)
    verify_cloud_inputs(root,pin,first-1,last)
    latest,cfg,bc = Experiment.restore(root)
    cfg.radiation.transient_ir && cfg.mesh.mode==:eulerian && 1<=first<=last<=latest.step ||
        error("Expected published fixed-grid angular history")
    ispath(out) && error("Need fresh output")
    initial = archived_cloud_state(root,cfg,first-1)
    a = initial
    volume = Titan.TimeRays.disk(a.r).volume
    for step in first:last
        b = archived_cloud_state(root,cfg,step)
        initial.r==a.r==b.r || error("Grid changed")
        change = ray_change(a,b)
        delta = change .- volume .* ir_change.(Ref(a),Ref(b),1:b.nz)
        peak = argmax(abs.(delta))
        # An independent difference to the initial state checks accumulation.
        total = ray_change(initial,b) .- volume .* ir_change.(Ref(initial),Ref(b),1:b.nz)
        row = (;step,dt=b.dt,delta=sum(delta),gross=sum(abs,delta),peak,peak_delta=delta[peak],
               frozen=sum(change[k] for k in eachindex(change) if ir_change(a,b,k)==0;init=0.),
               cumulative=sum(total),cumulative_gross=sum(abs,total))
        all(isfinite,values(row)) || error("Nonfinite energy")
        Experiment.append_row(out,row)
        a = b
    end
    verify_cloud_inputs(root,pin,first-1,last)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    ray_storage(ARGS[1:3]...,parse.(Int,ARGS[4:5])...)
end
