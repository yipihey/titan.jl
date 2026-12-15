# Audit two freely evolving continuations without interpolating either clock.
include("../scripts/cloud_stream_frames.jl")

function from_anchor(seed,geo)
    st=seed.st
    saved=seed.data
    # A single slab longer than the diameter flushes all prior light.
    # Otherwise the checkpoint must contain the entire history.
    h=saved["h"]
    @assert 0<length(h)<=2st.step
    @assert length(h)==2st.step || first(h)>2last(st.r)
    @assert size(saved["χ"])==size(saved["q"])==(st.nz,length(h))
    g=geo.disk
    a,b=CT.Field(g),CT.Field(g)
    for i in eachindex(h)
        CT.advance!(b,a,g,saved["χ"][:,i],saved["q"][:,i],h[i],saved["bath"];
                    projection=Val(:moment))
        CT.reduce_history!(b,128)
        a,b=b,a
    end
    @assert angular_digest(a)==saved["angular_sha256"]
    (;st,old=a,new=b)
end

function verify_endpoint(dir,k,contract,previous,geo,seed)
    packet=native_trial(dir,k,contract)
    st=packet.st
    @assert st.step==k && packet.cfg==seed.cfg && st.r==seed.st.r
    @assert Titan.State.clock_after(previous.st.time,previous.st.time_lo,st.dt)==(st.time,st.time_lo)
    data=h5open(read,joinpath(dir,"step-$k.h5"))
    @assert all(key->isequal(getproperty(st,key),data[string(key)]),(:T,:rho,:u,:w,:r))
    @assert isequal(st.x_chem[I_H2,:],data["xH2"]) && isequal(st.F[1,:],data["flux"])
    @assert seed.data["bath"]==packet.data["bath"]
    z=angular_step!(data,previous.old,previous.new,geo,seed.data["bath"],128,k,st)
    @assert angular_digest(z.old)==packet.data["angular_sha256"]
    (;st,z.old,z.new,data,z.power,z.raw,z.storage)
end

function compare_ends(a,b)
    x,y=a.st,b.st
    absmax(key)=maximum(abs,getproperty(x,key).-getproperty(y,key))
    relative(key)=maximum(abs,(getproperty(x,key).-getproperty(y,key))./getproperty(x,key))
    excess=maximum(abs,a.old.energy.-b.old.energy)
    (;T_K=absmax(:T),rho_rel=relative(:rho),u=absmax(:u),w=absmax(:w),
      hydrogen=maximum(abs,x.x_chem[I_H2,:].-y.x_chem[I_H2,:]),chemistry=absmax(:x_chem),
      nuclear=absmax(:Y_nuc),populations=absmax(:h2_pops),energy=absmax(:E),flux=absmax(:F),
      excess,ir_history=absmax(:ir_history))
end

function check(root,pin,schedule,archive,control,fast,out,stop;fixed=false)
    verify_cloud_inputs(root,pin,0,23)
    base=stream_contract(root,pin,schedule,128,true)
    trial=deepcopy(base)
    names=fixed ? ("cloud_flight_retry.jl","ir_flight.jl","cloud_error_terms.jl") :
                  ("cloud_fluence_trial.jl","ir_fluence.jl")
    for name in names
        trial["methods"][name]=Experiment.digest(joinpath(@__DIR__,"..","scripts",name))
    end
    first=fixed ? 73 : 40
    seed=native_trial(archive,first,base)
    @assert seed.st.step==first<stop
    geo=Rays.geometry(seed.st.r)
    a,b=from_anchor(seed,geo),from_anchor(seed,geo)
    mkdir(out)
    for k in first+1:stop
        a=verify_endpoint(control,k,base,a,geo,seed)
        b=verify_endpoint(fast,k,trial,b,geo,seed)
        x,y=a.st,b.st
        same_time=(x.time,x.time_lo)==(y.time,y.time_lo)
        same_state=isequal(x,y)
        same_data=isequal(a.data,b.data)
        offset=(y.time-x.time)+(y.time_lo-x.time_lo)
        record=(;step=k,x.time,x.time_lo,x.dt,offset,dt_change=y.dt-x.dt,
                 next_change=y.dt_next-x.dt_next,same_time,same_state,same_data,
                 control_depth=max(a.data["1"]["depth"],a.data["2"]["depth"]),
                 trial_depth=max(b.data["1"]["depth"],b.data["2"]["depth"]),
                 control_power_erg=a.power,trial_power_erg=b.power)
        Experiment.append_row(joinpath(out,"comparison.csv"),record)
        if same_time
            Experiment.append_row(joinpath(out,"matched.csv"),(;step=k,compare_ends(a,b)...))
        end
        fixed && !(same_time && same_state && same_data) && error("Changed step $k")
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    fixed=!isempty(ARGS) && first(ARGS)=="--fixed"
    fixed && popfirst!(ARGS)
    length(ARGS)==8 || error("Expected [--fixed] RUN PIN SCHEDULE SEED_DIR CONTROL TRIAL OUT LAST")
    check(ARGS[1:7]...,parse(Int,ARGS[8]);fixed)
end
