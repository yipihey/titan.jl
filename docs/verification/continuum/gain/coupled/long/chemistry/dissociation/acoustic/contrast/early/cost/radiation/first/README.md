# Fresh collapse with donor pressure

Solver 2596df8 passed the smoke, driver, workflow, integration,
solver and production checks. These include 12,309 solver checks
and 341 production checks. Validation used Julia 1.12.6 with -O0
and one thread including BLAS. The new cloud uses -O2.

The initial checkpoint state matches 341bbab exactly. The two
calculations also share the manifest, configuration and boundary.
We compared the entire [state](fields.csv), [forces](forces.csv)
and [H₂ profiles](lines.csv) at 514985351.5625 s. Through step 12,
the peak absolute temperature change at this endpoint is 3.33e−10 K
and the maximum fractional density difference is 2.11e−12.
These first steps are a control on early behaviour. They do not
reach the earlier radiation failure. The [checkpoint hashes](prefix.sha256)
refer to a new trajectory with its own inputs and solver provenance.

## Reproduce

Use WORK for the 2596df8 checkout, TRIAL for the 341bbab control,
TABLES for the recorded line sources, and new absolute paths for RUN
and OUT. ORIGINAL is the archived 2596df8 run. The prefix check accepts a longer managed run. Run from
the analysis checkout with the single-thread settings above.

```sh
set -e
mkdir "$OUT"
python3 -B scripts/cloud_prefix.py --at-least "$ORIGINAL" 12 "$HERE"
(cd "$WORK" && bin/titan run z19 --nz 100 --rtol 0.005 --compatible-gravity-work \
  --h2-tables "$TABLES" --every 1 --snap 1 --steps 512 --until 136853835481474.06 \
  --wall 14400 --out "$RUN")
for f in Manifest.toml config.toml boundary.toml
do
  cmp "$TRIAL/$f" "$RUN/$f"
done
h5diff -q "$TRIAL/ck/ck_000000000.h5" "$RUN/ck/ck_000000000.h5" /state
python3 -B scripts/compare_cloud_states.py "$TRIAL/ck/ck_000000012.h5" \
  "$RUN/ck/ck_000000012.h5" > "$OUT/fields.csv"
python3 -B scripts/compare_cloud_forces.py "$TRIAL" 12 "$RUN" 12 > "$OUT/forces.csv"
python3 -B scripts/compare_line_profiles.py "$TRIAL" 12 "$RUN" 12 > "$OUT/lines.csv"
```

Use the prefix check on ORIGINAL. Reproduction in a new
directory changes timing fields and provenance. Compare physical
fields separately. The scheduled continuation after reaching the
common time uses the same project and line tables, 128 additional
steps, a 10800 s wall budget and a checkpoint and profile every step.

## Resolution across the mesh

The [record](prefix.sha256) now includes the first 115 steps and
initial state. The two clocks first differ at step 21. All later
values below refer to individual snapshots. The solver revisions
and step numbers identify the snapshots without implying equal
elapsed times. The first-law sequence stops here at step 357 to avoid
the [failed radiation balances](../README.md).

| Solver and step | Peak zone | λⱼ / Δr at peak | Zone of minimum | Minimum |
|---|---:|---:|---:|---:|
| Donor 2596df8, 20 | 78 | 232.12 | 90 | 29.41 |
| Donor 2596df8, 96 | 78 | 220.01 | 90 | 28.62 |
| First law 341bbab, 202 | 1 | 1.3373e8 | 79 | 19.65 |
| First law 341bbab, 239 | 42 | 4,676 | 70 | 17.60 |
| First law 341bbab, 357 | 40 | 2,768 | 67 | 17.79 |
| Lower diffusion 601792e, 389 | 1 | 4.6895e6 | 63 | 17.80 |

Use the first maximum of checkpoint density in this table. Float32
log densities can tie in the viewer. At step 389 the local Jeans
wavelength spans millions of central widths but only about 18 local
widths in shell 63. The shell widths change across a wavelength on
this logarithmic grid. These ratios measure the local spacing only.
The smallest value identifies one place to examine during refinement.

The independent reduction uses full precision checkpoint densities,
radii and velocities. Multiply the local gas free-fall time by
√(32/3) and the sound speed. The viewer instead evaluates the
wavelength directly from Float32 log density, mean velocity and Mach
number. Both paths require the same exported Mach number and infer
the speed at the endpoint. The check is independent of the browser
arithmetic but shares the solver's sound speed model.

Use the saved TRIAL, ORIGINAL and the lower diffusion run LOW,
with each displayed under its original run number. The phone-layout
check compares the two exported columns for every zone, checks
the extrema in History CSV and exercises missing data. It bounds
errors using the half-spacing of each input to Float32 rounding,
propagated through the width difference, plus 32 machine epsilons
for the arithmetic. Across 2,000 values the largest absolute
fractional difference was 7.48e−6 or less.

```sh
set -e
python3 -B scripts/cloud_resolution.py "$TRIAL" 20 202 239 281 357 > "$OUT/adiabat.csv"
python3 -B scripts/cloud_resolution.py "$LOW" 20 261 389 > "$OUT/diffusion.csv"
python3 -B scripts/cloud_resolution.py "$ORIGINAL" 20 96 > "$OUT/current.csv"
node test/explorer_resolution.cjs "${URL}?run=run30" "$OUT/adiabat.csv"
node test/explorer_resolution.cjs "${URL}?run=run27" "$OUT/diffusion.csv"
node test/explorer_resolution.cjs "${URL}?run=run32" "$OUT/current.csv"
```
