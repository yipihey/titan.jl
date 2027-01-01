"""Read the historical 63-level ExoMol and Cloudy subset without loading v1."""
module H2Inputs
import SHA, TOML, Serialization
using Titan.Constants: H_PLANCK, C_LIGHT
using Titan.FreeEnergyEOS: _register_racppk!
using Titan.H2Levels: H2Model, H2Level, H2Transition, H2CollisionTable, H2Tables

const TABLES = joinpath(@__DIR__, "..", "docs", "verification", "h2", "tables.toml")

function _cache_path(root, manifest_sha::String, entries)
    isempty(DEPOT_PATH) && return nothing
    ctx = SHA.SHA2_256_CTX()
    SHA.update!(ctx, codeunits("titan_h2_inputs_v2|" * string(VERSION) * "|" * manifest_sha * "|" * abspath(root)))
    for (rel, _hash) in sort!(collect(entries); by = first)
        file = joinpath(root, rel)
        isfile(file) || error("Missing v1 H₂ input $file")
        st = stat(file)
        SHA.update!(ctx, codeunits("|" * rel * ":" * string(st.size) * ":" *
                                   string(reinterpret(UInt64, st.mtime)) * ":" *
                                   string(reinterpret(UInt64, st.ctime)) * ":" *
                                   string(st.inode)))
    end
    key = bytes2hex(SHA.digest!(ctx))
    dir = joinpath(first(DEPOT_PATH), "compiled", "titan_tables_cache")
    return joinpath(dir, "h2_" * key * ".jls")
end

function verified_paths(root)
    for (path, hash) in TOML.parsefile(TABLES)
        file = joinpath(root,path)
        isfile(file) || error("Missing v1 H₂ input $file")
        bytes2hex(open(SHA.sha256,file)) == hash || error("Changed v1 H₂ input $file")
    end
    (joinpath(root,"H2lines"),joinpath(root,"H2coll","cloudy","c25.00_extract","data","h2"))
end

function read_lines_with_states(dir)
    # Both the line subset and the complete equilibrium sum come from
    # these exact bytes. Check them again here to bind parsing to the hash.
    path = "1H2__RACPPK.states"
    data = read(joinpath(dir,path))
    bytes2hex(SHA.sha256(data)) == TOML.parsefile(TABLES)["H2lines/"*path] ||
        error("Changed H₂ spectrum")
    states = NamedTuple[]
    for line in eachline(IOBuffer(data))
        s = split(line)
        J,v = parse(Int,s[4]),parse(Int,s[5])
        push!(states,(;id=parse(Int,s[1]),v,J,E=parse(Float64,s[2]),g=parse(Float64,s[3])))
    end
    all_states = copy(states)
    _register_racppk!(all_states)
    filter!(s->s.v<=2 && s.J<=20,states)
    sort!(states,by=s->s.E)
    levels = H2Level[H2Level(i,s.v,s.J,s.E,s.E*H_PLANCK*C_LIGHT,s.g,isodd(s.J))
                     for (i,s) in enumerate(states)]
    ids = Dict(s.id=>i for (i,s) in enumerate(states))
    idx = zeros(Int,3,21)
    for s in levels
        idx[s.v+1,s.J+1] = s.idx
    end
    transitions = H2Transition[]
    for line in eachline(joinpath(dir,"1H2__RACPPK.trans"))
        s = split(line)
        u,l = get(ids,parse(Int,s[1]),0),get(ids,parse(Int,s[2]),0)
        (u == 0 || l == 0) && continue
        A = parse(Float64,s[3])
        ν = (levels[u].E_erg-levels[l].E_erg)/H_PLANCK
        B = C_LIGHT^2*A/(2H_PLANCK*ν^3)
        push!(transitions,H2Transition(u,l,A,ν,H_PLANCK*ν,B,levels[u].g/levels[l].g*B))
    end
    ortho = getproperty.(levels,:ortho)
    return H2Model(levels,transitions,idx,findall(ortho),findall(.!ortho)), all_states
end

read_lines(dir) = first(read_lines_with_states(dir))

function read_rates(path,model)
    T = Float64[]
    pairs = Tuple{Int,Int}[]
    rates = Vector{Float64}[]
    number(s) = parse(Float64,replace(s,r"[dD]"=>"e"))
    idx = model.idx_of
    for line in Iterators.drop(eachline(path),1)  # Cloudy file identifier
        s = split(strip(line))
        (isempty(s) || startswith(first(s),"#")) && continue
        if isempty(T)
            T = number.(s)
            continue
        end
        length(s) == length(T)+4 || error("Malformed rate table $path")
        v,J,w,K = parse.(Int,s[1:4])
        u,l = get(idx,(v+1,J+1),0),get(idx,(w+1,K+1),0)
        (u == 0 || l == 0) && continue
        push!(pairs,(u,l))
        push!(rates,number.(s[5:end]))
    end
    H2CollisionTable(T,pairs,permutedims(stack(rates)))
end

function load(root)
    entries = TOML.parsefile(TABLES)
    manifest_sha = bytes2hex(open(SHA.sha256, TABLES))
    cpath = _cache_path(root, manifest_sha, entries)
    if cpath !== nothing && isfile(cpath)
        cached = try
            open(Serialization.deserialize, cpath, "r")
        catch
            nothing
        end
        if cached isa Tuple{Vector{NamedTuple},H2Tables}
            all_states, tables = cached
            _register_racppk!(all_states)
            return tables
        end
    end
    lines,dir = verified_paths(root)
    model, all_states = read_lines_with_states(lines)
    files = (H="H_07",He="He_ORNL",Hp="Hp",H2o="H2ortho_LeBourlot",H2p="H2para_LeBourlot")
    tables = map(f->read_rates(joinpath(dir,"coll_rates_$(f).dat"),model),files)
    out = H2Tables(model,tables,manifest_sha)
    if cpath !== nothing
        try
            mkpath(dirname(cpath))
            tmp = cpath * ".tmp." * string(getpid()) * "." * string(Threads.threadid())
            open(io -> Serialization.serialize(io, (all_states, out)), tmp, "w")
            mv(tmp, cpath; force = true)
        catch
        end
    end
    return out
end
end
