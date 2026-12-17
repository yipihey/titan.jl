# Fixed-clock refinement of an accepted Run 84 TR-BDF2 step. Re-evaluate
# only the thermal scales. The held line field belongs to the saved rows.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
using Titan.Residuals: compute_scales
using LinearAlgebra: BLAS

function refine_thermal(lit,root,pin,out,step;trial_reference=nothing)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    verify_cloud_inputs(root,pin,step-1,step)
    tables=replay_tables(lit,root)
    function observe(a,s,b,cfg,bc,L,info,ledger)
        @assert cfg.radiation.matched_ir && a.r==s.r==b.r
        old_n=build_old_stage(a,cfg)
        old_s=combine_bdf2_old(a,s,cfg;bc,old_n)
        for (part,st,old,theta,h) in ((:tr,s,old_n,0.5,GAMMA),(:bdf,b,old_s,1.,C2))
            dt=h*info.dt_used
            any(compute_scales(st,cfg;dt).rad_therm) && error("Need uncombined energy rows")
            data=_line_snapshot(st,old,cfg,bc,L,dt,theta,nothing)
            for k in 1:st.nz
                energy=data[:dm][k]*data[:cs][k]^2
                @assert isfinite(energy) && energy>0
                Experiment.append_row(joinpath(out,"scales.csv"),
                    (;step,info.bins,seq=b.step-step+1,part,k,dt,energy))
            end
        end
    end
    refine_cloud_step(tables,root,out,step,[1,2,4];observe,trial_reference,radiation=true,
                      stage_records=true,save_substeps=true)
    verify_cloud_inputs(root,pin,step-1,step)
end

length(ARGS) in (5,6) || error("Expected LIT ROOT PIN OUT STEP [TRIAL_ENDPOINT]")
refine_thermal(ARGS[1:4]...,parse(Int,ARGS[5]);trial_reference=length(ARGS)==6 ? ARGS[6] : nothing)
