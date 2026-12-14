# Continue the independently verified native restart in a new directory.
# Use the archived clocks only as observation times and upper bounds.
include("cloud_density_cap.jl")
using Titan.PrimordialNet: I_HEP, I_HEPP

function ion_window(lit,root,pin,out,native,trial,start,stop,parts;balanced=false)
    parts in (1,2,4) && 1<=start<stop || error("Expected increasing steps and binary subdivision")
    verify_cloud_inputs(root,pin,start,stop)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    s,c=load_checkpoint(joinpath(native,"trial-$start.h5"))
    saved,other=load_checkpoint(joinpath(trial,"trial-$start.h5"))
    c==cfg==other && s.step==start && isequal(s,saved) || error("Unverified initial state")
    prev=archived_cloud_state(root,cfg,start)
    _clock(s)==_clock(prev) && prev.r==s.r || error("Wrong initial clock or grid")
    goals=typeof(_clock(s))[]
    for i in start+1:stop
        ref=archived_cloud_state(root,cfg,i)
        clock=_clock(prev)
        for j in 1:parts
            clock=Titan.State.clock_after(clock...,ref.dt/parts)
            push!(goals,clock)
        end
        clock==_clock(ref) || error("Inexact subdivision at $i")
        prev=ref
    end
    mkdir(out)
    function record(st,nk)
        Experiment.append_row(joinpath(out,"ions.csv"),(;step=st.step,
            Heplus=st.x_chem[I_HEP,1],Hepp=st.x_chem[I_HEPP,1]))
    end
    advance_window(lit,root,out,s,cfg,bc,goals,i->false;observe=record,balanced)
    verify_cloud_inputs(root,pin,start,stop)
end

balanced=length(ARGS)==10 && ARGS[10]=="--balanced"
length(ARGS)==9 || balanced || error("Expected TABLES RUN PIN OUT NATIVE TRIAL START STOP PARTS [--balanced]")
ion_window(ARGS[1:6]...,parse.(Int,ARGS[7:9])...;balanced)
