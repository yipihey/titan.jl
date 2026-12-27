# Offline response to a local split, using the existing conservative
# projection and unchanged TR-BDF2, transport and chemistry settings.
include(abspath("scripts/graded_line_interval.jl"))
module Nested
include(joinpath(@__DIR__,"..","..","..","mesh60","refine","audit.jl"))
end

function experiment(lit,root,out,parts,start)
    start in (3210,3629) && parts in (1,2,4) || error("Unknown trial")
    (;cfg,bc) = Experiment.restore(root)
    tables = replay_tables(lit,cfg)
    path = joinpath(root,"ck",@sprintf("ck_%09d.h5",start))
    s,c = load_checkpoint(path)
    @assert s.step==start && s.nz==209 && c==cfg
    mkdir(out)
    target = start==3629 ? 136594495938900. : 136594484332500.
    faces = [s.r[1]]
    for k in 1:s.nz
        # Shell 110 is the hot emitter and 111 the receiving cell.
        # Include one neighbor on either side, preserving every old face.
        if 109<=k<=112
            for i in 1:parts-1
                push!(faces,s.r[k]+(i/parts)*(s.r[k+1]-s.r[k]))
            end
        end
        push!(faces,s.r[k+1])
    end
    t,idx = Nested.refine_cloud(s,cfg,faces)
    Nested.balance!(s,t,idx,cfg,bc)
    parts==1 && !isequal(t,s) && error("Identity remap failed")
    report = Nested.defects(s,t,idx,cfg,bc)
    Experiment.append_row(joinpath(out,"initial.csv"),(;parts,hash=Experiment.digest(path),
        dT=maximum(abs(t.T[idx[k]]-s.T[k]) for k in 1:s.nz),report...))
    file = joinpath(out,"step-$start.h5")
    save_checkpoint(file,t,cfg)
    restored,c = load_checkpoint(file)
    @assert c==cfg && isequal(t,restored)
    println(report)
    flush(stdout)
    final = evolve_interval(tables,cfg,bc,restored,target,out,"both",nothing)
    prior,c = load_checkpoint(joinpath(out,"step-$(final.step-1).h5"))
    @assert c==cfg
    check = evolve_interval(tables,cfg,bc,prior,target,out,"restart",nothing)
    @assert isequal(final,check)
end

experiment(ARGS[1:3]...,parse.(Int,ARGS[4:5])...)
