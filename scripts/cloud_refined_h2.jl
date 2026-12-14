# Re-evaluate the actual central continuity equations on the saved
# TR and BDF states. No chemical channel summation or Float32 export.
include("refine_cloud_step.jl")
include("verified_cloud.jl")
using Titan.Residuals: idx_x

function central_rows(st,old,cfg,bc,L,dt,theta)
    sink = _line_snapshot(st,old,cfg,bc,L,dt,theta,nothing)
    rows = sink[:residual]
    (;mass=rows[L.id],tracer=rows[idx_x(L,I_H2)],
      chemistry=sink[:dm][1]*sink[:dxH2_dt][1])
end

function audit_refined_h2(lit,root,pin,out,pairs)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    mkdir(out)
    for (step,dir) in pairs
        verify_cloud_inputs(root,pin,step-1,step)
        start = archived_cloud_state(root,cfg,step-1)
        target = archived_cloud_state(root,cfg,step)
        L = Experiment.check_layout(start,cfg)
        function saved(file)
            st,c = Titan.load_checkpoint(joinpath(dir,file*".h5"))
            c==cfg && st.r==start.r || error("Grid or model mismatch")
            st
        end
        for n in (1,2,4)
            before = start
            last = saved("bins-$n")
            n==1 && !isequal(last,target) && error("Unmatched reference")
            _clock(last)==_clock(target) || error("Wrong clock")
            for i in 1:(last.step-start.step)
                stem = "bins-$n-step-$i"
                mid,after = saved(stem*"-tr-only"),saved(stem*"-end")
                dt = after.dt
                after.step==before.step+1 && Titan.State.clock_after(_clock(before)...,dt)==_clock(after) ||
                    error("Unmatched substep")
                old_n = build_old_stage(before,cfg)
                old_s = combine_bdf2_old(before,mid,cfg;bc,old_n)
                for (st,old,theta,h,weight) in ((mid,old_n,0.5,GAMMA*dt,1+B_BDF),(after,old_s,1.,C2*dt,1.))
                    r = central_rows(st,old,cfg,bc,L,h,theta)
                    all(isfinite,values(r)) || error("Nonfinite stage residual")
                    Experiment.append_row(joinpath(out,"$step.csv"),(;step,bins=n,i,theta,h,weight,r...))
                end
                before = after
            end
            isequal(before,last) || error("Substep archive mismatch")
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=6 && iseven(length(ARGS)) || error("Expected TABLES RUN PIN OUT STEP DIR [...]")
    audit_refined_h2(ARGS[1:4]...,[(parse(Int,ARGS[j]),ARGS[j+1]) for j in 5:2:length(ARGS)])
end
