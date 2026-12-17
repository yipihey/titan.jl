# Evaluate alternative LW starting values without changing the material
# state or the time-dependent radiation equations.
include("native_lw_block.jl")
include("../scripts/replay_tables.jl")
include("../scripts/lw_formal_guess.jl")

function guesses(lit,cache,out)
    x=deserialize(cache)
    (;st,cfg,bc)=x
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && x.theta==0.5
    replay_tables(lit,cfg)
    L=Experiment.check_layout(st,cfg)
    mkdir(out)
    original=formal_guess(st,x,cfg,bc,L,"original")
    for k in 1:st.nz
        Experiment.append_row(joinpath(out,"formal.csv"),(;k,E=original.E[k],F=original.F[k+1],
            h=original.h[k+1],old=x.old.E[3,k],trial=st.E[3,k]))
    end
    for mode in (:endpoint,:mean)
        y,shift=shifted_stage(x,cfg)
        if mode==:endpoint
            y.st.E[3,:].=original.E.+shift
            y.st.F[3,:].=original.F
        else
            y.st.E[3,1:end-1].=2 .* original.E[1:end-1]
            y.st.F[3,2:end-1].=2 .* original.F[2:end-1].-x.old.F[3,2:end-1]
        end
        a=lw_probe(y,cfg,bc,1,mkdir(joinpath(out,string(mode))),cfg.solver.newton_max_iter,Val(:response))
        for k in 1:st.nz
            Experiment.append_row(joinpath(out,"end.csv"),(;mode,k,status=a.entry.status,
                E=a.st.E[3,k]-shift[k],F=a.st.F[3,k+1],old=x.old.E[3,k]))
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    install_formal_guess()
    Base.invokelatest(guesses,ARGS...)
end
