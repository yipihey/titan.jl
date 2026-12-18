# Process-local comparison only. Never resume one of these snapshots.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
include("isotope_arithmetic.jl")
using LinearAlgebra: BLAS

function run_arithmetic(lit,root,input,out)
    mkdir(out)
    start,cfg = Titan.load_checkpoint(input)
    @assert start.step==706 && cfg.radiation.compensated_exchange
    @assert cfg.microphysics.include_deuterium && cfg.microphysics.include_nucnet
    @assert cfg.microphysics.kinetics==:primordial_coupled && cfg.microphysics.eos==:free_energy
    @assert cfg.hydro.gravity==:newtonian && cfg.mesh.mode==:eulerian
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    for parts in (1,2,4)
        dir = mkdir(joinpath(out,string(parts)))
        goals = [Titan.State.clock_after(_clock(start)...,start.dt_next*(j/parts)) for j in 1:parts]
        function record(stage,s,L,lines,res,ledger)
            seq = s.step-start.step
            @assert _clock(s)==goals[seq]
            save_checkpoint(joinpath(dir,"tr-only-$seq.h5"),stage,cfg)
            append_stage_rows(dir,707,parts,seq,seq,s,L,lines,res,ledger)
        end
        advance_window(lit,root,dir,copy(start),cfg,bc,goals,_->false;record_thermal=true,observe_stage=record)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    @assert Base.isprecompiled(Base.PkgId(Titan))
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && length(ARGS)==5
    @assert ARGS[1] in ("factored","both","fixed")
    ARGS[1] in ("both","fixed") && define_reference(;install=true)
    ARGS[1] in ("both","factored") && install_factored()
    Base.invokelatest(run_arithmetic,ARGS[2:end]...)
end
