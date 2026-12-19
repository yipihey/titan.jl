# Replaying the 100-shell control for physical inspection

Use the [a120310 source run](README.md), a fresh REPLAY and Julia
1.12.6 on one thread with BLAS limited to one. Run the replay at
3c592a2 and check it with e427ac1 or later.

```sh
julia -O0 --compiled-modules=existing --project=. --startup-file=no \
  scripts/replay_h2_sources.jl "$RUN" "$REPLAY" 342
python3 -B test/check_cloud_replay.py "$RUN" "$REPLAY"
```

This produced 343 frames. All original binary columns matched byte for
byte. The scalar series, field order and descriptions of the original
columns were preserved. The script checks the checkpoint configuration,
time and selected original fields, and verifies that recomputing
convective luminosity gives the stored Float32 profile. It does not
solve the radiation field again. The additional chemistry uses the
replay revision evaluated at the stored gas and radiation state.

The independent reader checked 411,600 logged flux and ratio samples
including omitted values against Float64 checkpoint arrays. It also
checked the central convective heating against luminosity and mass.
The initial relative-only comparison failed at step 1. The old mean
luminosity rounded to zero in solar units. The specific heating was
−3.67e−37 erg g⁻¹ s⁻¹. The test now allows half a binary32 spacing
for each of the two independently stored values, including subnormals.
This checks the quantization interval at zero without fitting a cutoff
to that sample.

Only for this complete replay, all 342 rows of export/perf.csv were
matched to the frames by step, elapsed seconds and step duration. Copy
that file unchanged to REPLAY/perf.csv to include the solver charts.
See [hashes](replay.sha256). The managed source run remains authoritative
for its energy ledger. The replay is labelled separately.

```sh
bin/titan explore "$REPLAY"
# In a second terminal set URL to the displayed loopback URL.
node test/explorer_hover.cjs "$URL"
node test/explorer_chemistry.cjs "$URL" "$REPLAY/sources.csv"
```

The phone viewer exposed the replay as a separate saved solution.
After adding the verified perf.csv, 55 charts had zero measured layout
shift across three horizontal axes and widths 375, 760, 1064 and 1300
CSS pixels. These are automated Chromium checks, including touch
emulation at 375 pixels. Before adding solver costs, the 48 charts
also passed at 320, 360 and 414 pixels. The seven H₂ chemistry probes
agreed with 240,100 rate values to binary32 precision.

At 3c592a2 the recorder passed 746 checks and the signed chemistry
passed 32. The direct two-step Eulerian check in 601792e reached
5,000,000 seconds. Both revisions passed 17 restart and 14 time and
error checks. These checks cover recording and workflow, independently
of the [radiation convergence limitation](../../../contraction/trace/rosseland/replay/refinement/README.md).
