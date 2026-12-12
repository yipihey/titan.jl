# Warm cost of one initial-state operator evaluation. No timestep taken.
# Julia arguments: TABLE_ROOT NEW_DIR COUPLED_RUN [COUPLED_RUN ...]
include("experiment.jl")
import Titan
using Titan.Trbdf2: H2Coupling, check_h2_mode, _line_snapshot, _transfer!, _with_lines
using Titan.Residuals: build_old_stage, EqLayout

function measure(dir,tables,out)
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
    lines.ws.pops == st.h2_pops || error("Population mismatch at step zero")
    coupled = _with_lines(old,transport.value,st.nz)
    probe = @timed snapshot(coupled)
    expected = open(joinpath(dir,"diagnostics.csv")) do file
        Dict(zip(split(readline(file),','),split(readline(file),',')))
    end
    volume = probe.value[:h2_volume]
    ws = lines.ws
    closure = sum(abs,probe.value[:h2_loss] .* volume .- diff(ws.luminosity))/sum(abs,ws.Λ_net .* volume)
    parse(Float64,expected["h2_escape"]) == last(ws.luminosity) || error("Escaping luminosity differs")
    parse(Float64,expected["h2_closure"]) == closure || error("Closure differs")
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
    tables = Experiment.H2Inputs.load(first(args))
    out = mkdir(args[2])
    measure(args[3],tables,nothing)
    for path in args[3:end]
        measure(path,tables,out)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && timings(ARGS)
