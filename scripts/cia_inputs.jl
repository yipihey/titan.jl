"""Project the verified v1 collision-induced absorption tables onto fixed wavenumbers."""
module CIAInputs
import SHA, TOML, Serialization
using Titan.CollisionInduced: Spectrum, PairSpectrum
using Titan.PrimordialNet: get_photo_table
using Titan.MultigroupOpacity: register_cia!

const TABLES = joinpath(@__DIR__, "..", "docs", "verification", "h2", "cia", "tables.toml")
digest() = bytes2hex(open(SHA.sha256,TABLES))

function _cache_path(root, entries, points)
    isempty(DEPOT_PATH) && return nothing
    ctx = SHA.SHA2_256_CTX()
    SHA.update!(ctx, codeunits("titan_cia_inputs_v2|" * string(VERSION) * "|" * digest() * "|" * abspath(root)))
    for (rel, _sha) in sort!(collect(entries); by = first)
        file = joinpath(root, rel)
        isfile(file) || error("Missing CIA input $rel")
        st = stat(file)
        SHA.update!(ctx, codeunits("|" * rel * ":" * string(st.size) * ":" *
                                   string(reinterpret(UInt64, st.mtime)) * ":" *
                                   string(reinterpret(UInt64, st.ctime)) * ":" *
                                   string(st.inode)))
    end
    pts_f64 = Float64[Float64(x) for x in points]
    SHA.update!(ctx, reinterpret(UInt8, pts_f64))
    key = bytes2hex(SHA.digest!(ctx))
    dir = joinpath(first(DEPOT_PATH), "compiled", "titan_tables_cache")
    return joinpath(dir, "cia_" * key * ".jls")
end

# The table registry is process-local. Every independent replay needs
# the same continuum setup as evolution, before the first opacity lookup.
function prepare(root,cfg,tables)
    isempty(cfg.microphysics.cia_tables_sha256) && return
    isnothing(root) && error("CIA requires the checkpoint's verified table root")
    register(root,cfg,tables)
end

function register(root,cfg,tables)
    m = cfg.microphysics
    m.cia_tables_sha256 == digest() || error("CIA manifest differs from configuration")
    tables !== nothing && tables.source_sha256 == m.h2_tables_sha256 || error("Missing matching line tables")
    pt = get_photo_table(cfg.radiation.ngroups,cfg.radiation.edges_ev)
    register_cia!(points->load(root,points),pt,tables.model.transitions,m.cia_tables_sha256)
end

# A HITRAN file is about 150 MB for H₂–He alone. Keep just one temperature
# block and project it onto the requested nodes before reading the next.
function hitran(path,points)
    t = Float64[]
    columns = Vector{Float64}[]
    open(path) do io
        while !eof(io)
            hdr = split(readline(io))
            lo,hi = parse.(Float64,hdr[2:3])
            n = parse(Int,hdr[4])
            n == hi-lo+1 || error("Expected unit wavenumber spacing in $path")
            push!(t,parse(Float64,hdr[5]))
            # In the pinned 2011 files each spectral record is two
            # fixed-width fields plus LF. Validate both bracketing nodes.
            block = String(read(io,22*n))
            sizeof(block) == 22*n || error("Truncated CIA block in $path")
            function sample(i)
                offset = 22*(i-1)
                parse(Float64,SubString(block,offset+1,offset+10)) == lo+i-1 ||
                    error("Invalid CIA grid in $path")
                parse(Float64,SubString(block,offset+11,offset+21))
            end
            column = map(points) do s
                lo <= s <= hi || return 0.
                i = min(floor(Int,s-lo)+1,n-1)
                f = s-(lo+i-1)
                max((1-f)*sample(i)+f*sample(i+1),0.)
            end
            push!(columns,column)
        end
    end
    PairSpectrum(t,reduce(hcat,columns))
end

# Preserve the v1 Borysow extension. The amagat conversion cancels in
# the ratios. No new frequency support is created outside HITRAN.
function extend_molecular(p,points,path)
    rows = [parse.(Float64,split(l)) for l in eachline(path) if occursin(r"^\s*[0-9]",l)]
    grid = first.(rows)
    last(p.temperature)==3000 && all(>(0),diff(grid)) && all(r->length(r)==8,rows) ||
        error("Unexpected Borysow data")
    warm = repeat(p.k[:,end],1,4)
    for (q,s) in enumerate(points)
        first(grid) <= s <= last(grid) || continue
        j = max(searchsortedfirst(grid,s),2)
        w = (s-grid[j-1])/(grid[j]-grid[j-1])
        value(i) = (1-w)*rows[j-1][i] + w*rows[j][i]
        reference = value(4)
        reference > 0 || continue
        for i in 1:4
            warm[q,i] *= value(4+i)/reference
        end
    end
    PairSpectrum([p.temperature;4000.:1000.:7000.],hcat(p.k,warm))
end

function load(root,points)
    all(x->isfinite(x) && x>=0,points) && !isempty(points) || error("Invalid CIA wavenumbers")
    entries = TOML.parsefile(TABLES)
    cpath = _cache_path(root, entries, points)
    if cpath !== nothing && isfile(cpath)
        cached = try
            open(Serialization.deserialize, cpath, "r")
        catch
            nothing
        end
        cached isa Spectrum && return cached
    end
    for (name,sha) in entries
        bytes2hex(open(SHA.sha256,joinpath(root,name))) == sha || error("Changed CIA input $name")
    end
    pair(label) = hitran(joinpath(root,"CIA","H2-"*label*"_2011.cia"),points)
    spec = Spectrum(extend_molecular(pair("H2"),points,joinpath(root,"CIA","borysow","cia_h2h2.dat")),
                    pair("He"),pair("H"))
    if cpath !== nothing
        try
            mkpath(dirname(cpath))
            tmp = cpath * ".tmp." * string(getpid()) * "." * string(Threads.threadid())
            open(io -> Serialization.serialize(io, spec), tmp, "w")
            mv(tmp, cpath; force = true)
        catch
        end
    end
    return spec
end
end
