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

function audit_native(lit,root,pin,schedule,series,project,trial,out,k)
    verify_cloud_inputs(root,pin,0,23)
    base=stream_contract(root,pin,schedule,128,true)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    seed=native_trial(series,k-1,base)
    geo=Rays.geometry(seed.st.r)
    contract=native_contract(base,project,joinpath(series,"checkpoint-$(k-1)"))
    mkdir(out)
    a=inspect_path(out,k,:original,series,base,seed,geo,1)
    b=inspect_leg(out,trial,contract,seed,geo,:native,cfg,bc)
    @assert a.state.st.step==b.state.st.step==k
    @assert a.state.st.dt==b.state.st.dt==seed.st.dt_next
    matched(out,k,:original,a,:native,b)
    verify_cloud_inputs(root,pin,0,23)
end

length(ARGS)==9 || error("Expected TABLES RUN PIN SCHEDULE SERIES PROJECT TRIAL OUT STEP")
audit_native(ARGS[1:8]...,parse(Int,ARGS[9]))
