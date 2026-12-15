# Replay native chemical trials into separate, disposable explorer frames.
# A clean solver checkout supplies the recorder and the line transfer.
using Titan
using Titan.ExplorerFrame: explorer_frame,record_frame!,recorder_open
using Titan.Trbdf2: H2Coupling
using Titan.PrimordialNet: I_HP,I_HEP,I_HEPP
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("verified_cloud.jl")
include("replay_tables.jl")

function export_trial(root,pin,anchor,start,trial,stop,goal,cfg,bc,rates,out,commit)
    dir=joinpath(out,basename(trial))
    mkdir(dir)
    rec=recorder_open(dir)
    verify_cloud_inputs(root,pin,[start,goal])
    begin_ref=archived_cloud_state(root,cfg,start)
    end_ref=archived_cloud_state(root,cfg,goal)
    lines=H2Coupling(rates,begin_ref.nz)
    clock(st)=(st.time,st.time_lo)
    previous=clock(begin_ref)
    for step in start:stop
        path=joinpath(step==start ? anchor : trial,"trial-$step.h5")
        sha=Experiment.digest(path)
        st,c=load_checkpoint(path)
        expected=step==start ? previous : Titan.State.clock_after(previous...,st.dt)
        c==cfg && st.step==step && st.r==begin_ref.r && expected==clock(st) ||
            error("Trial state mismatch at $step")
        step>start && clock(st)<=previous && error("Non-increasing clock")
        previous=clock(st)
        # Requires exact reproduction of stored line populations.
        frame=explorer_frame(st,cfg;bc,lines,sink=rec.sink)
        # Retain the central traces even below the range of binary32.
        for (name,id) in (("centre_xHp",I_HP),("centre_xHep",I_HEP),("centre_xHepp",I_HEPP))
            name in frame.scal_names && error("Duplicate scalar")
            push!(frame.scal_names,name)
            push!(frame.scalars,st.x_chem[id,1])
        end
        record_frame!(rec,st,cfg;bc,frame)
        sha==Experiment.digest(path) || error("Changed trial during replay")
        Experiment.append_row(joinpath(dir,"inputs.csv"),(;step,sha,commit))
    end
    previous==clock(end_ref) || error("Wrong final clock")
    verify_cloud_inputs(root,pin,[start,goal])
    println((;trial=basename(trial),start,stop,goal))
    flush(stdout)
end

function frame_trials(lit,root,pin,out,anchor,start,goal,pairs)
    project=pkgdir(Titan)
    isempty(read(`git -C $project status --porcelain`,String)) || error("Use a clean solver checkout")
    commit=readchomp(`git -C $project rev-parse HEAD`)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    rates=replay_tables(lit,root)
    mkdir(out)
    for (trial,stop) in pairs
        export_trial(root,pin,anchor,start,trial,stop,goal,cfg,bc,rates,out,commit)
    end
    commit==readchomp(`git -C $project rev-parse HEAD`) &&
        isempty(read(`git -C $project status --porcelain`,String)) || error("Solver changed")
end

length(ARGS)>=9 && isodd(length(ARGS)) || error("TABLES RUN PIN OUT ANCHOR START GOAL (TRIAL STOP)...")
frame_trials(ARGS[1:5]...,parse.(Int,ARGS[6:7])...,[(ARGS[i],parse(Int,ARGS[i+1])) for i in 8:2:length(ARGS)])
