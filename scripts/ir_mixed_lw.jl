# Load with -L before ir_mixed_trial.jl in the native LW project.
# Run from an original checkpoint only. Keep all coupled convergence,
# angular transport and timestep checks in the two archived drivers.
@assert basename(PROGRAM_FILE)=="ir_mixed_trial.jl" && length(ARGS)==7
const folder=ARGS[7]
const count_lw=Ref(0)

function trial_read(path::String,cfg,initial,contract)
    @assert Experiment.digest(joinpath(path,"stream.h5")) in values(inputs)
    state=read_reference(path,cfg,initial,contract)
    contract["methods"][basename(@__FILE__)]=Experiment.digest(@__FILE__)
    state
end

function run_cloud(lit,root,pin,schedule,dir::String,capacity,ray_rows,stop,resume)
    @assert dir==folder && ray_rows
    pinned("ir_mixed_trial.jl","a251d328fb9a7544c570b95a8f8221bca7ced7296fe590b0e343c00c42abb35a")
    name="cloud_lw_native.jl"
    source=pinned(name,"08d80e936d92bd2dae441d9c300fb5de26404f0b61e75d4a1bf4c213bea60682")
    # Install the original native solver callback once. The mixed driver
    # already installed the radiation rows and owns the loop. Read the
    # original solver contract via the mixed reader, then record the
    # mixed transport methods alongside the new solver in the child.
    first_line=first(findfirst("include(\"cloud_gas_rows.jl\")",source))
    end_line=first(findfirst("k=parse(Int,ARGS[7])",source))-1
    text=amend(source[first_line:end_line],
        "use_ray_rows!(ARGS[2])"=>"",
        "state=read_stream(path,cfg,initial,base)"=>"""
            state=invoke(trial_read,NTuple{4,Any},path,cfg,initial,base)
            contract["format"]=base["format"]
            contract["ancestor"]=base["ancestor"]
            merge!(contract["methods"],base["methods"])""")
    load_fragment(name,text)
    Base.invokelatest(invoke,run_cloud,NTuple{9,Any},
                      lit,root,pin,schedule,dir,capacity,ray_rows,stop,resume)
end
