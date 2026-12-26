# Run with the solver project and unmodified checkpoint loader.
include(abspath("scripts/graded_line_interval.jl"))
include("intervals.jl")
using Titan.StellarDiagnostics: surfaces

function passage(lit,root,replay,out,interval="shell78",previous=nothing,tight=nothing)
    start,stop,k,prior = interval_spec(interval)
    isnothing(prior)==isnothing(previous) || error("Wrong previous replay")
    (interval=="advance")==(!isnothing(tight)) || error("Wrong refinement inputs")
    replay_tables(lit,root)
    cfg = Titan.load_config(joinpath(root,"config.toml"))
    archived(i) = joinpath(root,"ck",@sprintf("ck_%09d.h5",i))
    first_state,c0 = load_checkpoint(archived(start))
    c0==cfg || error("Wrong configuration")
    elapsed(s) = (s.time-first_state.time)+(s.time_lo-first_state.time_lo)
    mkdir(out)
    function sample(label,range,path,expected)
        for i in range
            s,c = load_checkpoint(path(i))
            c==expected && s.step==i && s.r==first_state.r || error("Changed inputs")
            marker = surfaces(s,c)
            row = (;label,step=i,elapsed=elapsed(s),s.dt,x=s.x_chem[I_H2,k],
                   T=s.T[k],u=s.u[k],marker.R_accretion_shock,marker.M_surface,
                   marker.Mdot_surface,marker.R_hydrostatic)
            Experiment.append_row(joinpath(out,"passage.csv"),row)
        end
    end
    sample("control",start:stop,i->i==stop ? joinpath(replay,"control.h5") : archived(i),cfg)
    initial = something(prior,start)
    origin = isnothing(prior) ? archived(start) : joinpath(previous,"step-$prior.h5")
    if !isnothing(prior)
        strip(readlines(joinpath(replay,"origin.csv"))[2])=="$prior,"*Experiment.digest(origin) ||
            error("Changed trial origin")
    end
    last = maximum(parse(Int,m[1]) for f in readdir(replay)
        for m in eachmatch(r"^step-(\d+)\.h5$",f))
    sample("trial",initial:last,i->i==initial ? origin : joinpath(replay,"step-$i.h5"),cfg)
    if !isnothing(tight)
        sample("tight",1224:1606,i->joinpath(tight,"ck",@sprintf("ck_%09d.h5",i)),
               Titan.load_config(joinpath(tight,"config.toml")))
    end
end
passage(ARGS...)
