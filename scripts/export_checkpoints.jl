# Build the Pop III explorer export (frames.f32, frames.json, track.csv) from the checkpoints of a v2 production run.
#
#     julia -t 8 --project=. scripts/export_checkpoints.jl <rundir> [outdir]      (outdir default: <rundir>/export)
#
# Reads <rundir>/ck/ck_NNNNNNN.h5 (READ-ONLY; safe on the directory of a job that is still writing: checkpoints are written
# by tmp-file + rename, a file that fails to open is skipped with a warning).  Frames come from the SAME function and writer as
# the live recorder of scripts/run_production.jl (Titan.ExplorerFrame.explorer_frame / record_frame!).  The BoundarySpec is not
# stored in checkpoints; it is rebuilt from the ABN02 IC exactly as run_production.jl does.
using Printf
using Titan, Titan.IO, Titan.ExplorerFrame
include(joinpath(@__DIR__, "..", "benchmarks", "abn02_popiii.jl"))

function main()
    rundir = ARGS[1]
    outdir = length(ARGS) >= 2 ? ARGS[2] : joinpath(rundir, "export")
    ckdir = joinpath(rundir, "ck")
    files = sort(filter(f -> occursin(r"^ck_\d+\.h5$", basename(f)), readdir(ckdir; join = true)))
    isempty(files) && error("no checkpoints in $ckdir")
    bcs = Dict{Int,Any}()
    bc_for(st, cfg) = get!(bcs, st.nz) do
        # same builder arguments as scripts/run_production.jl (the boundary spec does not depend on the integrator/dt arguments)
        build_abn02_state(; nz = st.nz, include_dm = true, include_convection = true, include_h2_ali = true,
                          include_nucnet = true, include_neutrinos = true, integrator = :trbdf2,
                          dt_init = 2.0e6, dt_max = 1.0e13, newton_tol = 1e-6, dterr_rtol = 0.03).bc
    end
    t0 = time()
    nok, nskip = export_checkpoint_dir(files, outdir, bc_for; load = load_checkpoint)
    dt = time() - t0
    fb = filesize(joinpath(outdir, "frames.f32"))
    @printf("EXPORT frames=%d skipped=%d bytes=%d seconds=%.1f s_per_frame=%.2f out=%s\n", nok, nskip, fb, dt, dt / max(nok, 1), outdir)
end
main()
