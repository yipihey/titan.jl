# Warm cost of one initial-state operator evaluation. No timestep taken.
# Julia arguments: TABLE_ROOT NEW_DIR COUPLED_RUN [COUPLED_RUN ...]
include("experiment.jl")
using SHA
import Titan
using Titan.Trbdf2: H2Coupling, check_h2_mode, _line_snapshot, _transfer!, _with_lines
using Titan.Residuals: build_old_stage, EqLayout

function evaluate_cloud(dir,tables)
    st,cfg = Titan.load_checkpoint(joinpath(dir,"ck","ck_000000000.h5"))
    bc = Experiment.read_boundary(joinpath(dir,"boundary.toml"))
    lines = H2Coupling(tables,st.nz)
    check_h2_mode(st,cfg,lines)
    st.step == 0 || error("Expected initial cloud")
    old = build_old_stage(st,cfg)
    L = EqLayout(cfg)
    snapshot(h) = _line_snapshot(st,h,cfg,bc,L,st.dt_next,1.0,nothing)
    prep = @timed snapshot(old)
    transport = @timed _transfer!(lines,prep.value,cfg,bc)
    coupled = _with_lines(old,transport.value,st.nz)
    probe = @timed snapshot(coupled)
    expected = open(joinpath(dir,"diagnostics.csv")) do file
        Dict(zip(split(readline(file),','),split(readline(file),',')))
    end
    volume = probe.value[:h2_volume]
    ws = lines.ws
    closure = sum(abs,probe.value[:h2_loss] .* volume .- diff(ws.luminosity))/sum(abs,ws.Λ_net .* volume)
    (;st,lines,ws,volume,expected,closure,prep,transport,probe)
end

function measure(dir,tables,out,same_compiler)
    (;st,lines,ws,volume,expected,closure,prep,transport,probe) = evaluate_cloud(dir,tables)
    ws.pops == st.h2_pops || error("Population mismatch at step zero")
    parse(Float64,expected["h2_escape"]) == last(ws.luminosity) || error("Escaping luminosity differs")
    recorded = parse(Float64,expected["h2_closure"])
    if same_compiler && recorded != closure
        error("Closure differs from checkpoint ($recorded vs $closure)")
    end
    # Cross-compiler probes also record unrounded array digests. Compare
    # baseline and candidate at the same optimization level before adoption.
    digest(x) = bytes2hex(sha256(reinterpret(UInt8,vec(x))))
    if out !== nothing
        raw = (;nz=st.nz,pops=digest(ws.pops),beta=digest(ws.β_eff),Jeff=digest(ws.J_eff),
            net=digest(ws.Λ_net),continuum=digest(ws.Λ_cont),L=digest(ws.luminosity),
            loss=digest(probe.value[:h2_loss]),volume=digest(volume),recorded,closure)
        Experiment.append_row(joinpath(out,"digests.csv"),raw)
    end
    row = (;nz=st.nz,prep_s=prep.time,transfer_s=transport.time,probe_s=probe.time,
        transfer_allocated_bytes=transport.bytes,workspace_bytes=Base.summarysize(lines),
        escaped_erg_s=last(lines.ws.luminosity))
    if out !== nothing
        Experiment.append_row(joinpath(out,"timings.csv"),row)
        println(row)
        flush(stdout)
    end
end

function timings(args)
    same_compiler = last(args) != "--cross-compiler"
    same_compiler || (args = args[1:end-1])
    tables = Experiment.H2Inputs.load(first(args))
    out = mkdir(args[2])
    measure(args[3],tables,nothing,same_compiler)
    for path in args[3:end]
        measure(path,tables,out,same_compiler)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && timings(ARGS)
