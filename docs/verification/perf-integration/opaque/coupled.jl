# Use f441d875 for all components except the formal line solve.
include(abspath("scripts/graded_line_options.jl"))
module Candidate
using Titan: Constants, MeshMotion, H2Levels, FermiDirac
end
Base.include(Candidate,abspath("src/kinetics/H2Lines.jl"))
import Titan.H2Lines: solve_h2_ali!, H2ALIWorkspace, SpectralContinuum
const method = Ref(:archive)
const calls = Ref(0)
const New = Candidate.H2Lines
const V = AbstractVector{Float64}

function solve_h2_ali!(ws::H2ALIWorkspace,r::V,T::V,nH::V,nH2::V,nHe::V,nHp::V,ne::V,
                       χ::SpectralContinuum;kwargs...)
    calls[] += 1
    if method[]===:archive
        original = Tuple{H2ALIWorkspace,V,V,V,V,V,V,V,Union{SpectralContinuum,V}}
        return invoke(solve_h2_ali!,original,ws,r,T,nH,nH2,nHe,nHp,ne,χ;kwargs...)
    end
    @assert fieldnames(H2ALIWorkspace)==fieldnames(New.H2ALIWorkspace)
    shared = New.H2ALIWorkspace((getfield(ws,f) for f in fieldnames(H2ALIWorkspace))...)
    spectral = New.SpectralContinuum(χ.χ,χ.jν)
    New.solve_h2_ali!(shared,r,T,nH,nH2,nHe,nHp,ne,spectral;opaque_core=method[]===:opaque,kwargs...)
end

function replay(lit,root,out,steps...)
    tables = replay_tables(lit,root)
    (;cfg,bc) = Experiment.restore(root)
    @assert Threads.nthreads()==Experiment.BLAS.get_num_threads()==1
    mkdir(out)
    for i in parse.(Int,steps)
        paths = [joinpath(root,"ck",@sprintf("ck_%09d.h5",k)) for k in (i-1,i)]
        (st,a),(ref,b) = load_checkpoint.(paths)
        @assert a==b==cfg && st.step+1==ref.step==i
        folder = mkdir(joinpath(out,string(i)))
        previous = nothing
        for (tag,m) in (("control",:archive),("full",:full),("opaque",:opaque),("repeat",:opaque))
            method[]=m
            calls[]=0
            result = line_trial(tables,st,ref,cfg,bc,folder,tag)
            @assert calls[]>0
            @assert result !== nothing
            tag=="repeat" && @assert isequal(result.st,previous)
            previous = result.st
            Experiment.append_row(joinpath(folder,"calls.csv"),(;tag,count=calls[],
                start=Experiment.digest(paths[1]),stop=Experiment.digest(paths[2])))
        end
    end
end
replay(ARGS...)
