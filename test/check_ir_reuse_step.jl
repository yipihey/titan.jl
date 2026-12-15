# Replay a contiguous interval from its native bundle in an isolated
# process. No checkpoint with a modified solver leaves the temporary tree.
using SHA, LinearAlgebra
length(ARGS)==9 || error("Expected TABLES RUN PIN SCHEDULE SERIES OUT direct|reuse FIRST LAST")
const reuse_ir=ARGS[7]=="reuse"
@assert reuse_ir || ARGS[7]=="direct"
include("../scripts/lw_diagnostic_setup.jl")
reuse_ir && include("../scripts/ir_trial_reuse.jl")

function verify_replay(lit,root,pin,schedule,series,out,start,stop)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && 1<=start<=stop
    parent=joinpath(series,"checkpoint-$(start-1)")
    contract=stream_contract(root,pin,schedule,128,true)
    _,cfg,_=Experiment.restore(root;exact_runtime=true)
    initial=archived_cloud_state(root,cfg,0)
    mkdir(out)
    mktempdir() do tmp
        dir=joinpath(tmp,"trial")
        run_cloud(lit,root,pin,schedule,dir,128,true,stop,parent)
        # Restarting loses the H2 input cache. Include all changed
        # transfer counts in the report, independent of IR reuse.
        for k in start:stop
            line(path,file)=only(filter(s->startswith(s,"$k,"),readlines(joinpath(path,file))))
            @assert line(series,"steps.csv")==line(dir,"steps.csv")
            name="step-$k.h5"
            @assert isequal(h5open(read,joinpath(dir,name)),h5open(read,joinpath(series,name)))
            endpoint(path)=read_stream(joinpath(path,"checkpoint-$k"),cfg,initial,contract)
            a,s,_=endpoint(dir)
            b,t,_=endpoint(series)
            @assert isequal(a,b) && angular_digest(s.old)==angular_digest(t.old)
            r=split(line(dir,"restart.csv"),',')
            ref=split(line(series,"restart.csv"),',')
            @assert r[[1,2,5,6,7,8,9]]==ref[[1,2,5,6,7,8,9]]
            Experiment.append_row(joinpath(out,"verified.csv"),(;step=k,angular=angular_digest(s.old),
                original_transfers=ref[3],transfers=r[3],newton_retries=r[5],error_retries=r[6],
                checkpoint=Experiment.digest(joinpath(series,"checkpoint-$k","stream.h5"))))
        end
        for name in ("steps.csv","cost.csv")
            cp(joinpath(dir,name),joinpath(out,name))
        end
        requests=sum(parse(Int,split(r,',')[8]) for r in readlines(joinpath(dir,"steps.csv"))[2:end])
        m=reuse_ir ? runtime[].scratch[IRTrialMemo] : nothing
        hits=isnothing(m) ? 0 : m.hits
        eligible=isnothing(m) ? missing : m.requests
        reuse_ir && @assert 0<hits<eligible<=requests
        Experiment.append_row(joinpath(out,"sweeps.csv"),(;start,stop,requests,eligible,hits,
            evaluations=requests-hits))
    end
end

use_ray_rows!(ARGS[2])
Base.invokelatest(verify_replay,ARGS[1:6]...,parse.(Int,ARGS[8:9])...)
