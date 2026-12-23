# Isolate GPU dispatch in an offline replay, never in a production worker.
module Predictor
include("graded_metal_predictor.jl")
end
include("graded_line_interval.jl")
using Titan.H2Lines: H2ALIWorkspace, SpectralContinuum
using Titan.H2Levels: H2Tables
import Titan.H2Lines: material_field!

const enabled = Ref(false)
const passes = Tuple{Int,Int,Bool}[]

function material_field!(ws::H2ALIWorkspace,tables::H2Tables,r,ρ,T,nH,nH2,nHe,nHp,ne,
                         χ::SpectralContinuum;kwargs...)
    sig = Tuple{H2ALIWorkspace,H2Tables,Vararg{Any,9}}
    solve() = invoke(material_field!,sig,ws,tables,r,ρ,T,nH,nH2,nHe,nHp,ne,χ;kwargs...)
    Predictor.remaining[] = Int(enabled[])
    Predictor.cpu_passes[] = 0
    fallback = false
    field = try
        solve()
    catch err
        # A GPU update reaching the population tolerance on its own is
        # insufficient. Recompute from the standard initial guess on CPU.
        err isa Predictor.NeedsCPU && enabled[] || rethrow()
        Predictor.remaining[] = 0
        fallback = true
        solve()
    end
    Predictor.cpu_passes[]>0 || error("Missing Float64 verification")
    push!(passes,(Int(enabled[]),Predictor.cpu_passes[],fallback))
    field
end

function metal_step(lit,root,out,arg)
    Threads.nthreads()==1 && Experiment.BLAS.get_num_threads()==1 || error("One thread required")
    tables = replay_tables(lit,root)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    step = parse(Int,arg)
    paths = [joinpath(root,"ck",@sprintf("ck_%09d.h5",i)) for i in (step-1,step)]
    hashes = Experiment.digest.(paths)
    (s,a),(ref,b) = load_checkpoint.(paths)
    a==cfg==b && s.step==step-1 && ref.step==step<=latest.step || error("Invalid references")
    mkdir(out)
    Experiment.append_row(joinpath(out,"inputs.csv"),(;step,start=hashes[1],stop=hashes[2]))
    for label in ("cold","warm_gpu","control","hybrid")
        enabled[] = label in ("warm_gpu","hybrid")
        empty!(passes)
        Predictor.gpu_seconds[] = 0.0
        trial = line_trial(tables,s,ref,cfg,bc,out,label)
        trial===nothing && error("Trial did not reach the reference time")
        trial.transfers==length(passes)>0 || error("Missing transfers")
        st = trial.st
        Experiment.append_row(joinpath(out,"controller.csv"),
            (;step,label,st.dt_next,central_T=st.T[1],central_xH2=st.x_chem[I_H2,1],
              gpu_s=Predictor.gpu_seconds[],exact=isequal(st,ref)))
        for (i,(gpu,cpu,fallback)) in enumerate(passes)
            Experiment.append_row(joinpath(out,"passes.csv"),(;step,label,i,gpu,cpu,fallback))
        end
    end
    hashes==Experiment.digest.(paths) || error("Reference changed")
end
abspath(PROGRAM_FILE)==(@__FILE__) && metal_step(ARGS...)
