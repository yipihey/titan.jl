# Run from the repo root. Use only the pinned detector on saved endpoints.
using HDF5, Printf, SHA
const SimState = NamedTuple
let source = read(`git show c1aec9a9945948e0f21ddb2b5aec627d0b7a000f:src/solver/ErrorControl.jl`, String)
    @assert bytes2hex(sha256(source)) == "72dd347c30f81705f61265ad48dd5c20ff9c5679f738ab45f1dd9cfd1b6ed243"
    start = findfirst("@inline function _accretion_shock_pair", source)
    Base.include_string(@__MODULE__, source[first(start):last(findnext("\nend",source,last(start)))])
end

function state(root,step)
    h5open(joinpath(root,"ck",@sprintf("ck_%09d.h5",step)), "r") do f
        T,rho,r,u,m = (read(f,"state/$key") for key in ("T","rho","r","u","m"))
        nz=length(T)
        @assert nz==length(rho)==209 && nz+1==length(r)==length(u)==length(m)
        (;nz,T,rho,r,u,m)
    end
end

function audit(root)
    prev = state(root,3594)
    next_step = 3595
    counts = Dict{Tuple{String,String},Vector{Int}}()
    detected = 0
    for line in Iterators.drop(eachline(joinpath(root,"step_errors.csv")),1)
        fields = split(line,',')
        step = parse(Int,fields[1])
        step < 3595 && continue
        step > 5902 && break
        fields[6]=="true" || continue
        @assert step==next_step
        now = state(root,step)
        hot = _accretion_shock_pair(prev,now)
        detected += hot>0
        family,k,component = fields[7:9]
        inside = hot>0 && parse(Int,k) in (hot,hot+1)
        row = get!(counts,(family,component),zeros(Int,3))
        row[1] += 1
        row[2] += hot>0
        row[3] += inside && family in ("T","x","E")
        prev = now
        next_step += 1
    end
    @assert next_step==5903 && sum(r[2] for r in values(counts))==detected
    println("family,component,accepted,detected,peak_in_weighted_pair")
    for key in sort!(collect(keys(counts)))
        println(join((key...,counts[key]...),','))
    end
end
audit(only(ARGS))
