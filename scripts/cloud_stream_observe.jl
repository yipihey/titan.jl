# Read-only stage accounting on the pinned Run 66 trajectory. Before
# continuing, reproduce the parent's last step from its own predecessor.
using SHA, LinearAlgebra
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh process")
length(ARGS)==8 || error("Expected TABLES RUN PIN SCHEDULE SERIES OUT PARENT STOP")
const recorder=bytes2hex(sha256(read(@__FILE__)))
const driver=joinpath(@__DIR__,"cloud_ir_coupled.jl")
src=read(driver,String)
@assert bytes2hex(sha256(src))=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde"
body=first(split(src,"if ARGS==[\"--test\"]"))
# The driver requires a fresh process, checked above. Keep its methods,
# solver and checkpoint contract unchanged.
Base.include_string(Main,replace(body,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh Julia process\")"=>""),driver)

# Specialize only the output method and forward to the unmodified writer.
function record!(dir::String,st,stage,before,L,r,s,measured,nlinear,cfg,bc)
    invoke(record!,NTuple{11,Any},dir,st,stage,before,L,r,s,measured,nlinear,cfg,bc)
    a,b=r.h2.midpoint,r.h2.endpoint
    @assert a.newton+b.newton<=r.niters && a.gmres+b.gmres<=nlinear
    # These are retained stages. The accepted attempt can also contain a
    # discarded endpoint solve after cross-stage reuse fails.
    angular=angular_digest(s.endpoint)
    for (name,row) in ((:midpoint,a),(:endpoint,b))
        Experiment.append_row(joinpath(dir,"stages.csv"),
            (;step=st.step,st.time,st.time_lo,st.dt,stage=name,row.solves,row.newton,
              row.gmres,row.relative,row.thermal,angular,recorder,
              other_newton=r.niters-a.newton-b.newton,other_gmres=nlinear-a.gmres-b.gmres))
    end
end

function observed_leg(lit,root,pin,schedule,series,out,parent,stop)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && 1<parent<stop
    @assert !ispath(out)
    contract=stream_contract(root,pin,schedule,128,true)
    _,cfg,_=Experiment.restore(root;exact_runtime=true)
    initial=archived_cloud_state(root,cfg,0)
    bundle(dir,k)=joinpath(dir,"checkpoint-$k")
    snapshot(dir)=read_stream(bundle(dir,parent),cfg,initial,contract)
    trial=mktempdir() do tmp
        replay=joinpath(tmp,"replay")
        run_cloud(lit,root,pin,schedule,replay,128,true,parent,bundle(series,parent-1))
        reference=only(filter(x->startswith(x,"$parent,"),readlines(joinpath(series,"steps.csv"))))
        @assert reference==only(readlines(joinpath(replay,"steps.csv"))[2:end])
        profile(dir)=h5open(read,joinpath(dir,"step-$parent.h5"))
        @assert isequal(profile(replay),profile(series))
        a,s,history=snapshot(replay)
        b,t,original=snapshot(series)
        @assert isequal(a,b) && angular_digest(s.old)==angular_digest(t.old)
        @assert length(history)==length(original)
        @assert all(isequal(getfield(x,k),getfield(y,k)) for (x,y) in zip(history,original)
                    for k in fieldnames(LightSlab))
        read(joinpath(replay,"stages.csv"))
    end
    # Always consume the original bundle and construct a fresh workspace.
    @assert Experiment.digest(@__FILE__)==recorder
    run_cloud(lit,root,pin,schedule,out,128,true,stop,bundle(series,parent))
    @assert Experiment.digest(@__FILE__)==recorder
    write(joinpath(out,"parent-stages.csv"),trial)
end

use_ray_rows!(ARGS[2])
Base.invokelatest(observed_leg,ARGS[1:6]...,parse.(Int,ARGS[7:8])...)
