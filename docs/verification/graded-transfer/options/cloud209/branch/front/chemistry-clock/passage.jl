# Run with the solver project and unmodified checkpoint loader.
include(abspath("scripts/graded_line_interval.jl"))
using Titan.StellarDiagnostics: surfaces

function passage(lit,root,replay,out,interval="shell78")
    start,stop,k = interval=="shell78" ? (1514,1554,78) :
                   interval=="core" ? (954,1092,66) : error("Unknown interval")
    replay_tables(lit,root)
    cfg = Titan.load_config(joinpath(root,"config.toml"))
    archived(i) = joinpath(root,"ck",@sprintf("ck_%09d.h5",i))
    first_state,c0 = load_checkpoint(archived(start))
    c0==cfg || error("Wrong configuration")
    elapsed(s) = (s.time-first_state.time)+(s.time_lo-first_state.time_lo)
    mkdir(out)
    for label in ("control","trial")
        last = label=="control" ? stop : maximum(parse(Int,m[1]) for f in readdir(replay)
            for m in eachmatch(r"^step-(\d+)\.h5$",f))
        for i in start:last
            path = if i==start
                archived(i)
            elseif label=="control"
                i==last ? joinpath(replay,"control.h5") : archived(i)
            else
                joinpath(replay,"step-$i.h5")
            end
            s,c = load_checkpoint(path)
            c==cfg && s.step==i && s.r==first_state.r || error("Changed inputs")
            marker = surfaces(s,cfg)
            row = (;label,step=i,elapsed=elapsed(s),s.dt,x=s.x_chem[I_H2,k],
                   T=s.T[k],u=s.u[k],marker.R_accretion_shock,marker.M_surface,
                   marker.Mdot_surface,marker.R_hydrostatic)
            Experiment.append_row(joinpath(out,"passage.csv"),row)
        end
    end
end
passage(ARGS...)
