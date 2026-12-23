# Extract one stationary line field for the optional GPU recurrence benchmark.
include("compare_h2_sweeps.jl")
using Serialization
const HL = Titan.H2Lines

function ray_input(lit,root,arg,out)
    tables = Experiment.H2Inputs.load(lit)
    input = inputs(root,parse(Int,arg),tables,lit)
    (;x,spectrum,st) = input
    grid = HL._grid(x.T,x.u,2)
    rays = HL._rays(x.r,x.u,1)
    all(i->rays[i].first==i,eachindex(rays)) || error("Expected one ray per shell")
    coeff = HL._coefficients(tables.model,x.T,x.T_cmb;spectral=true)
    HL._update_lines!(coeff,tables.model,st.h2_pops,x.n[2])
    profile,path = ray_geometry(grid,rays)
    nb,nz = length(grid.v),st.nz
    data = (;profile,path,alpha=coeff.α,eta=coeff.η,chi=spectrum.χ,emission=spectrum.jν,bg=coeff.bg)
    trace_reference(data,input.sha,nb,nz,out)
end

function ray_geometry(grid,rays)
    nb,nz = length(grid.v),length(rays)
    ray_geometry!(zeros(nb,nz,nz,2),zeros(nz,nz),grid,rays)
end

@inline function ray_profile(grid,ray,k,leg,b)
    v = (grid.v[b]-(leg==1 ? -1 : 1)*ray.shift[k])/grid.widths[k]
    abs(v)<HL._PROFILE_WIDTHS ? exp(-v*v)/(sqrt(π)*grid.widths[k]) : 0.0
end

function ray_geometry!(profile,path,grid,rays)
    nb,nz = length(grid.v),length(grid.widths)
    fill!(profile,0)
    for (i,ray) in enumerate(rays)
        copyto!(view(path,:,i),ray.path)
    end
    for (i,ray) in enumerate(rays), k in ray.first:nz, leg in 1:2, b in 1:nb
        profile[b,k,i,leg] = ray_profile(grid,ray,k,leg,b)
    end
    profile,path
end

function trace_reference(data,sha,nb,nz,out)
    (;profile,path,alpha,eta,chi,emission,bg) = data
    reference = Array{Float64}(undef,nb,length(bg),nz)
    function trace!()
        @inbounds for i in 1:nz, l in eachindex(bg), b in 1:nb
            intensity = bg[l]
            for leg in 1:2
                for k in (leg==1 ? (nz:-1:i) : (i:nz))
                    ds = path[k,i]
                    p = profile[b,k,i,leg]*ds
                    e,q,_ = HL._weights(alpha[l,k]*p+chi[l,k]*ds)
                    intensity = intensity*e+(eta[l,k]*p+emission[l,k]*ds)*q
                end
            end
            reference[b,l,i] = intensity
        end
    end
    trace!()
    elapsed = @elapsed trace!()
    all(isfinite,reference) || error("Invalid reference")
    ispath(out) && error("Choose a new output")
    serialize(out,(;data,reference,elapsed,sha))
    println((;sha,elapsed,shape=size(reference)))
end
abspath(PROGRAM_FILE)==(@__FILE__) && ray_input(ARGS...)
