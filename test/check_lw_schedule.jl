# Hold the accepted time grid fixed across methods. Read only native
# endpoints for the profile differences. Never resample either history.
include("check_stream_lw_path.jl")

function verify_schedule(lit,root,pin,schedule,series,trial,out,first_step,last_step)
    verify_cloud_inputs(root,pin,0,23)
    base=stream_contract(root,pin,schedule,128,true)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    seed=native_trial(series,first_step-1,base)
    geo=Rays.geometry(seed.st.r)
    contract=method_contract(lw_trial_contract(base,trial,cfg,:partition),("partition_schedule.jl",))
    contract["trial"]["steps"]=Experiment.digest(joinpath(series,"steps.csv"))
    steps=energy_rows(joinpath(trial,"steps.csv"))
    @assert first_step<=last_step && length(steps)==last_step-first_step+1
    mkdir(out)
    original=inspect_path(out,first_step,:original,series,base,seed,geo,length(steps))
    result=inspect_leg(out,trial,contract,seed,geo,:scheduled,cfg,bc)
    matched(out,first_step,:original,original,:scheduled,result)
    centres=energy_rows(joinpath(out,"centres.csv"))
    for (row,trial_centre) in zip(steps,centres)
        j=parse(Int,row.step)
        @assert row.step==trial_centre.step
        a=native_trial(series,j,base)
        b=native_trial(trial,j,contract)
        @assert a.st.r==b.st.r && a.cfg==b.cfg
        @assert (a.st.time,a.st.time_lo,a.st.dt)==(b.st.time,b.st.time_lo,b.st.dt)
        centre=first(check_lw(out,j,:original,a.st,cfg,bc))
        @assert centre.face==2 && centre.bath==0
        area=face_area(a.st.r[2],true)
        # Reconstruct the radiation energy from the saved source history
        # independently of the sequential replay above.
        d=compare_ends(from_anchor(a,geo),from_anchor(b,geo))
        delta=maximum(abs,a.st.E[3,:].-b.st.E[3,:])
        Experiment.append_row(joinpath(out,"profiles.csv"),
            (;step=j,a.st.time,a.st.time_lo,a.st.dt,d...,
              LW_delta=delta,over_peak=delta/maximum(a.st.E[3,:]),
              reference_power=area*centre.flux,reference_required=area*(C_LIGHT*centre.target),
              scheduled_power=trial_centre.measured,scheduled_required=trial_centre.required))
    end
    @assert length(centres)==length(steps)
    verify_cloud_inputs(root,pin,0,23)
end

length(ARGS)==9 || error("Expected TABLES RUN PIN SCHEDULE REFERENCE TRIAL OUT FIRST LAST")
verify_schedule(ARGS[1:7]...,parse(Int,ARGS[8]),parse(Int,ARGS[9]))
