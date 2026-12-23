# Compare accepted checkpoints by step number, retaining the clock difference.
# The parent can keep running. Only inspect a published common prefix.
include("graded_line_options.jl")

function branch_history(lit,parent,root,out,last_step;restart=false)
    pinned = joinpath(root,"parent")
    base = Experiment.restore(pinned;exact_runtime=true)
    trial = Experiment.restore(root;exact_runtime=true)
    original = Experiment.restore(parent;exact_runtime=true)
    first = base.st.step
    first < last_step <= min(trial.st.step,original.st.step) || error("Unpublished comparison")
    original.cfg==base.cfg || error("Parent configuration changed")
    check_iteration_branch(root,base.cfg,trial.cfg)
    for name in ("boundary.toml","Manifest.toml")
        Experiment.digest(joinpath(parent,name))==Experiment.digest(joinpath(root,name)) ||
            error("Changed $name")
    end
    path(dir,i) = joinpath(dir,"ck",@sprintf("ck_%09d.h5",i))
    Experiment.digest(path(parent,first))==Experiment.digest(path(pinned,first)) ||
        error("Different parent checkpoint")
    function load(dir,i,cfg)
        file = path(dir,i)
        sha = Experiment.digest(file)
        st,c = load_checkpoint(file)
        st.step==i && st.r==base.st.r && cfg==c && sha==Experiment.digest(file) ||
            error("Unexpected or changed checkpoint at step $i")
        (;st,sha)
    end
    mkdir(out)
    previous = (base.st,base.st)
    for step in first:last_step
        a,b = load(parent,step,base.cfg),load(root,step,trial.cfg)
        s,t = a.st,b.st
        if step==first
            isequal(s,base.st) && isequal(s,t) || error("Changed initial state")
        else
            for (old,new) in zip(previous,(s,t))
                Titan.State.clock_after(refinement_clock(old)...,new.dt)==refinement_clock(new) ||
                    error("Expected free adaptive steps")
            end
        end
        # Preserve low words when comparing nearly identical solutions.
        delta(x,y,lo,tail) = (x-y)+(lo-tail)
        rho = maximum(abs(delta(t.rho[k],s.rho[k],Titan.State.density_tail(t,k),
                                Titan.State.density_tail(s,k)))/s.rho[k] for k in 1:s.nz)
        peak(x,y) = maximum(abs,x.-y)
        fraction(i) = peak(view(t.x_chem,i,:),view(s.x_chem,i,:))
        row = (;step,parent_sha=a.sha,trial_sha=b.sha,time_s=s.time,time_lo_s=s.time_lo,
               trial_s=t.time,trial_lo_s=t.time_lo,delta_s=delta(t.time,s.time,t.time_lo,s.time_lo),
               dt_s=s.dt,trial_dt_s=t.dt,rho,T=peak(t.T,s.T),u=peak(t.u,s.u),
               h2=fraction(I_H2),hd=fraction(Titan.PrimordialNet.I_HD),
               population=peak(t.h2_pops,s.h2_pops),central_K=t.T[1],central_rho=t.rho[1])
        all(x->!(x isa Number)||isfinite(x),values(row)) || error("Invalid comparison")
        Experiment.append_row(joinpath(out,"history.csv"),row)
        for g in axes(s.E,1)
            tail(state,k) = g<=size(state.E_lo,1) ? state.E_lo[g,k] : 0.
            diff = maximum(abs(delta(t.E[g,k],s.E[g,k],tail(t,k),tail(s,k))) for k in 1:s.nz)
            flux = peak(view(t.F,g,:),view(s.F,g,:))
            scale = maximum(abs,view(s.E,g,:))
            Experiment.append_row(joinpath(out,"radiation.csv"),(;step,g,diff,flux,scale))
        end
        if restart && step==last_step
            # Replay the requested pair even if either worker has advanced.
            tables = replay_tables(lit,root)
            line_trial(tables,previous[2],t,trial.cfg,trial.bc,out,"control")
        end
        previous = (s,t)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==5 || (length(ARGS)==6 && ARGS[6]=="--restart") ||
        error("Expected TABLES PARENT CHILD OUT LAST_COMMON_STEP [--restart]")
    branch_history(ARGS[1:4]...,parse(Int,ARGS[5]);restart=length(ARGS)==6)
end
