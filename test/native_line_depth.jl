# Exercise the typed solver directly on the earlier Run 63 cloud.
# No stage hooks or modifications of an accepted state.
using LinearAlgebra: BLAS
include("../scripts/cloud_line_window.jl")

function test_native(lit,root,pin,out,method="secant2",refine="1")
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    @assert method in ("secant","secant2") && refine in ("1","10","100")
    verify_cloud_inputs(root,pin,214,215)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    @assert cfg.solver.h2_iteration===:secant
    start=archived_cloud_state(root,cfg,214)
    goal=_clock(archived_cloud_state(root,cfg,215))
    d=Titan.Config.config_to_dict(cfg)
    d["solver"]["h2_iteration"]=method
    d["solver"]["h2_coupling_tol"]=cfg.solver.h2_coupling_tol/parse(Int,refine)
    trial=Titan.Config.config_from_dict(d)
    @assert trial.solver.h2_iteration===Symbol(method)
    advance_window(lit,root,mkdir(out),start,trial,bc,[goal],i->false;allow_be=true)
    verify_cloud_inputs(root,pin,214,215)
    saved,options=Titan.load_checkpoint(joinpath(out,"trial-215.h5"))
    @assert options==trial && isequal(saved,start) && _clock(saved)==goal
    method=="secant2" && refine=="1" || return
    # The archived window was warm after 214. This independent restart
    # must pay for that exact cache hit. All numerical results must match.
    ref=joinpath(@__DIR__,"../docs/verification/z19-ion-secant/newton/secant/predictor/215")
    for name in ("sequence.csv","radiation.csv")
        file=readlines(joinpath(ref,name))
        header,row=readlines(joinpath(out,name))
        @assert header==first(file)
        keys=split(header,',')
        original=split(last(file),',')
        current=split(row,',')
        @assert length(keys)==length(original)==length(current)
        for (key,old,new) in zip(keys,original,current)
            if key=="goal"
                @assert (old,new)==("2","1")
            elseif key=="transfers"
                @assert parse(Int,new)==parse(Int,old)+1
            elseif key=="reuses"
                @assert (old,new)==("1","0")
            else
                @assert old==new (key,old,new)
            end
        end
    end
end
test_native(ARGS...)
