# Offline proposal test. Reconstruct rejection history from the previous
# checkpoint so the final step also tests the restart path.
include("../../../replay.jl")

function hold(lit,root,out)
    first = 5091
    target = 136594552449000.
    (;cfg,bc) = Experiment.restore(root)
    tables = replay_tables(lit,cfg)
    mkdir(out)
    function archived(i)
        path = joinpath(root,"ck",@sprintf("ck_%09d.h5",i))
        st,c = load_checkpoint(path)
        @assert st.step==i && c==cfg
        Experiment.append_row(joinpath(out,"inputs.csv"),(;step=i,hash=Experiment.digest(path)))
        st
    end
    before = archived(first-1)
    start = archived(first)
    function state(i)
        i==first-1 && return before
        i==first && return start
        first_state(out,i,cfg)
    end
    function proposal_cap(st)
        prev = state(st.step-1)
        @assert prev.step+1==st.step
        st.ctrl.n_reject_err>prev.ctrl.n_reject_err ? st.dt : Inf
    end
    last = evolve_interval(tables,cfg,bc,start,target,out,"both",nothing;proposal_cap)
    replay = evolve_interval(tables,cfg,bc,state(last.step-1),target,out,"restart",nothing;proposal_cap)
    @assert isequal(last,replay)
end

hold(ARGS...)
