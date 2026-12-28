# Compare the original proposals with one hold immediately after an error retry.
include("../../replay.jl")

const FIRST,LAST,TARGET = Dict("120"=>(4937,4945,136594544288000.),
                               "119"=>(4775,4782,136594536978000.))[ARGS[5]]

function trial(lit,root,out)
    (;cfg,bc) = Experiment.restore(root)
    tables = replay_tables(lit,cfg)
    mkdir(out)
    function archived(i)
        path = joinpath(root,"ck",@sprintf("ck_%09d.h5",i))
        s,c = load_checkpoint(path)
        @assert i==s.step && c==cfg
        Experiment.append_row(joinpath(out,"inputs.csv"),(;step=i,hash=Experiment.digest(path)))
        s
    end
    prev,start = archived(FIRST-1),archived(FIRST)
    @assert refinement_clock(start)<(TARGET,0.)<refinement_clock(archived(LAST))
    state(i) = i==FIRST-1 ? prev : i==FIRST ? start : first_state(out,i,cfg)
    function cap(s)
        # Reconstruct from the preceding checkpoint on restart as well.
        prior = state(s.step-1)
        retries = s.ctrl.n_reject_err-prior.ctrl.n_reject_err
        @assert retries>=0
        retries>0 ? s.dt : Inf
    end
    path(s,label) = evolve_interval(tables,cfg,bc,s,TARGET,out,label,nothing;proposal_cap=cap)
    last = path(start,"both")
    @assert isequal(last,path(state(last.step-1),"restart"))
end

if ARGS[4] in ("reference","control")
    run_pulse(ARGS[1:3]...,ARGS[4]=="reference" ? "reference" : "trial";first_step=FIRST,last_step=LAST,target=TARGET)
elseif ARGS[4]=="trial"
    trial(ARGS[1:3]...)
else
    error("Expected reference, control or trial")
end
