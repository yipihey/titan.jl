# Recompute H2 on a frozen step-zero gas state. Report sensitivity to
# numerical changes separately from the exact checks in h2_timing.jl.
# Julia arguments: TABLE_ROOT NEW_DIR COUPLED_RUN [COUPLED_RUN ...]
include("h2_timing.jl")

function compare_operator(dir,tables,out)
    (;st,lines,ws,expected,closure,transport) = evaluate_cloud(dir,tables)
    L0 = parse(Float64,expected["h2_escape"])
    δp = abs.(ws.pops .- st.h2_pops)
    row = (;run=basename(dir),nz=st.nz,transfer_s=transport.time,
        allocated_bytes=transport.bytes,workspace_bytes=Base.summarysize(lines),
        max_shell_L1=maximum(sum(δp;dims=1)),peak_abs=maximum(δp),
        relative_escape=(last(ws.luminosity)-L0)/L0,
        closure_before=parse(Float64,expected["h2_closure"]),closure)
    if out !== nothing
        Experiment.append_row(joinpath(out,"operator.csv"),row)
        println(row)
        flush(stdout)
    end
end

function compare_all(args)
    tables = Experiment.H2Inputs.load(first(args))
    out = mkdir(args[2])
    compare_operator(args[3],tables,nothing)
    for dir in args[3:end]
        compare_operator(dir,tables,out)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && compare_all(ARGS)
