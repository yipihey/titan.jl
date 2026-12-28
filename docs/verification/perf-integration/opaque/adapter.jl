module Candidate
using Titan: Constants, MeshMotion, H2Levels, FermiDirac
end
Base.include(Candidate,abspath("src/kinetics/H2Lines.jl"))
import Titan.H2Lines: solve_h2_ali!, H2ALIWorkspace, SpectralContinuum
const method = Ref(:archive)
const calls = Ref(0)
const iterations = Int[]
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
    result = New.solve_h2_ali!(shared,r,T,nH,nH2,nHe,nHp,ne,spectral;opaque_core=method[]===:opaque,kwargs...)
    push!(iterations,result.niters)
    result
end
