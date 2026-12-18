# Recover both accepted quadrature points and held-field rows. The
# midpoint dump is scratch data with no valid restart clock.
include("trial_hot_polish.jl")

function capture(lit,root,initial,reference,out)
    mkdir(out)
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    for parts in (1,2,4)
        dir = mkdir(joinpath(out,string(parts)))
        a,cfg = Titan.load_checkpoint(initial)
        @assert a.step==706 && cfg.radiation.compensated_exchange
        goals = [Titan.State.clock_after(_clock(a)...,a.dt_next*(i/parts)) for i in 1:parts]
        function record(stage,s,L,lines,res,ledger)
            target,c = Titan.load_checkpoint(joinpath(reference,string(parts),"trial-$(s.step).h5"))
            @assert c==cfg && isequal(target,s)
            seq=s.step-706
            @assert _clock(s)==goals[seq]
            save_checkpoint(joinpath(dir,"tr-only-$seq.h5"),stage,cfg)
            append_stage_rows(dir,707,parts,seq,seq,s,L,lines,res,ledger)
        end
        advance_window(lit,root,dir,a,cfg,bc,goals,_->false;record_thermal=true,observe_stage=record)
        for file in ("sequence.csv","radiation.csv")
            @assert read(joinpath(dir,file))==read(joinpath(reference,string(parts),file))
        end
    end
end

@assert Base.isprecompiled(Base.PkgId(Titan))
@assert BLAS.get_num_threads()==Threads.nthreads()==1 && length(ARGS)==6
@assert ARGS[1] in ("original","polish")
ARGS[1]=="polish" && install_probe(;apply=true)
Base.invokelatest(capture,ARGS[2:end]...)
