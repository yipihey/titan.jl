# Use the original solver for the independent replay of an experimental
# checkpoint. Only the explicitly identified solver files may differ.
include("check_stream_lw_path.jl")

function native_contract(base,project,parent)
    c=method_contract(base,("cloud_lw_native.jl","cloud_gas_rows.jl",
                            "stream_lw_block.jl","stream_lw_response.jl"))
    c["trial"]=Dict("native_lw"=>true,"parent"=>Experiment.digest(joinpath(parent,"stream.h5")))
    names=("ActiveSet","AngularPreconditioner","GMRES","NewtonKrylov","NewtonScaling")
    for name in names
        file="src/solver/$name.jl"
        digest=Experiment.digest(joinpath(project,file))
        @assert digest!=get(c["solver"],file,nothing)
        c["solver"][file]=digest
    end
    c
end

function check_first(trial,contract,single,single_contract,k)
    a=native_trial(trial,k,contract)
    b=native_trial(single,k,single_contract)
    # The provenance explicitly records the longer stopping point.
    # Native HDF5 bytes can contain different file creation times.
    @assert isequal(a.st,b.st) && a.cfg==b.cfg
    @assert keys(a.data)==keys(b.data)
    for key in setdiff(keys(a.data),("contract","native"))
        @assert isequal(a.data[key],b.data[key])
    end
    @assert isequal(h5open(read,joinpath(trial,"step-$k.h5")),
                    h5open(read,joinpath(single,"step-$k.h5")))
    @assert first(energy_rows(joinpath(trial,"steps.csv")))==only(energy_rows(joinpath(single,"steps.csv")))
    # The extra method digest and stopping step change the contract length.
    # Each byte count belongs to its own file. All restart data must agree.
    function restart(dir,row)
        @assert parse(Int,row.bytes)==filesize(joinpath(dir,"checkpoint-$k","stream.h5"))
        Base.structdiff(row,NamedTuple{(:bytes,)})
    end
    @assert restart(trial,first(energy_rows(joinpath(trial,"restart.csv"))))==
            restart(single,only(energy_rows(joinpath(single,"restart.csv"))))
end

function audit_native(lit,root,pin,schedule,series,project,trial,out,k,last_step=k,single=nothing)
    verify_cloud_inputs(root,pin,0,23)
    base=stream_contract(root,pin,schedule,128,true)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    seed=native_trial(series,k-1,base)
    geo=Rays.geometry(seed.st.r)
    contract=native_contract(base,project,joinpath(series,"checkpoint-$(k-1)"))
    @assert last_step>=k && (isnothing(single) || last_step>k)
    if last_step>k
        window=method_contract(contract,("native_lw_window.jl",))
        window["trial"]["last_step"]=last_step
        if !isnothing(single)
            check_first(trial,window,single,contract,k)
        end
        contract=window
    end
    mkdir(out)
    n=last_step-k+1
    a=inspect_path(out,k,:original,series,base,seed,geo,n)
    b=inspect_leg(out,trial,contract,seed,geo,:native,cfg,bc)
    @assert a.state.st.step==b.state.st.step==last_step
    @assert native_trial(series,k,base).st.dt==native_trial(trial,k,contract).st.dt==seed.st.dt_next
    clock(st)=(st.time,st.time_lo)
    if clock(a.state.st)==clock(b.state.st)
        matched(out,last_step,:original,a,:native,b)
    else
        @assert n>1
        @info "Different final clocks. Compare only coincident states." last_step
    end
    verify_cloud_inputs(root,pin,0,23)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in 9:11 || error("Expected TABLES RUN PIN SCHEDULE SERIES PROJECT TRIAL OUT STEP [LAST [SINGLE]]")
    first_step=parse(Int,ARGS[9])
    final_step=length(ARGS)>9 ? parse(Int,ARGS[10]) : first_step
    audit_native(ARGS[1:8]...,first_step,final_step,length(ARGS)==11 ? ARGS[11] : nothing)
end
