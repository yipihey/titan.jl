# Why Run 60 gets cheaper per step while line opacity increases

The [accepted gas solve count](work.csv) drops from 34 to four.
At both ends each gas solve needs about three Newton iterations.
The decrease occurs during rapid compression, while the timestep
contracts by a factor of 1,143. It does not imply faster progress
per year of physical time.

| Step | Δt (s) | [Peak line τ](depth.csv) | Central loss × Δt / cₛ² | Gas solves | Newton | GMRES |
|---:|---:|---:|---:|---:|---:|---:|
| 266 | 386,721,820 | 49.5 | 0.6683 | 34 | 109 | 4,002 |
| 280 | 51,621,132 | 341.7 | 0.08782 | 21 | 67 | 2,351 |
| 288 | 21,777,665 | 912.4 | 0.02751 | 10 | 37 | 971 |
| 300 | 4,461,222 | — | 0.0004878 | 6 | 18 | 207 |
| 316 | 338,269 | — | −0.00000146 | 4 | 12 | 95 |

These five steps each have zero extra calls and no retries. The
depth replay stops at 288. The [central scale](acoustics.csv) uses
the signed endpoint loss per gram after continuum return, multiplied
by the full timestep and divided by the local sound speed squared.
A negative value indicates line heating. The solver tests a difference
between two fields at each stage. This endpoint scale illustrates the
strength of line coupling and cannot measure that difference.

## Isolating the timestep

Start with checkpoint 265, fixed mesh, ordinary iteration and the same
tolerances. Compare the first TR stage in the [original](../iterations.csv),
[half](../half/iterations.csv) and [quarter](../quarter/iterations.csv)
traces. The initial peak thermal mismatch is in shell 2 in all three.

| Fraction of step 266 | First mismatch | Second / first | Solves to pass both tests |
|---:|---:|---:|---:|
| 1 | 0.036915 | 0.709 | 17 |
| 1/2 | 0.010838 | 0.574 | 12 |
| 1/4 | 0.003298 | 0.420 | 9 |

Shortening the step reduces both the initial mismatch and its persistence.
The full interval costs 234 Newton iterations as quarters versus 109 as one
step. This favors improving the coupling iteration for speed. The timestep
must still resolve the changing gas state.

## Line transfer at fixed gas states

All [15 transfers](refinement.csv) converged in three population iterations.
The three base replays required exactly the archived populations. The
[check](../../../../../test/check_line_resolution.py) matches the accepted
escaping luminosities and independently sums [shell differences](profile.csv)
and luminosity divergence. Each profile change below is the sum of absolute
shell changes divided by the earlier sum of absolute losses.

| Step | Double frequency sampling | Double rays | Base to finest | Medium to finest | Escaping power change, base to finest |
|---:|---:|---:|---:|---:|---:|
| 266 | 3.54 × 10⁻¹¹ | 0.235% | 0.319% | 0.0846% | −0.306% |
| 280 | 1.13 × 10⁻¹⁰ | 0.245% | 0.344% | 0.0996% | −0.332% |
| 288 | 1.29 × 10⁻¹⁰ | 0.239% | 0.340% | 0.1005% | −0.328% |

The first column is a fraction. Base, medium and finest use 100, 200
and 400 rays with 2, 4 and 8 samples per line width. Angular sampling
dominates the measured [differences](resolution.csv). The finest calculation
is itself approximate. These comparisons do not establish accuracy for
other stages or accumulated errors in the time evolution.

## Reproduction

Use the [original environment](../README.md) with a fresh OUT directory.
The mobile check used the public explorer with the query
`?run=run60&view=line-step`. It compared 232 values over 58 steps.

```bash
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G")
p=docs/verification/z19-gravity-time/line-work/decline
python3 -B scripts/cloud_prefix.py "$Z" 316 "$OUT/full" --extend
tail -16 "$OUT/full/prefix.sha256" | cmp - "$p/prefix.sha256"
python3 -B scripts/cloud_line_work.py "$OUT/full" 259 316 "$OUT/steps"
cmp "$OUT/steps/work.csv" "$p/work.csv"
python3 -B scripts/cloud_acoustics.py "$Z" 259 316 | cmp - "$p/acoustics.csv"
python3 -B scripts/cloud_prefix.py "$Z" 288 "$OUT/d"
"${j[@]}" scripts/line_depths.jl "$TABLES" "$OUT/depth" "$Z" 0 288
python3 -B scripts/check_line_depths.py "$TABLES" "$Z" "$OUT/d" "$OUT/depth" --explorer \
  | awk -F, 'NR==1 || $1>=259' | cmp - "$p/depth.csv"
"${j[@]}" scripts/line_refinement.jl "$TABLES" "$Z" "$OUT/d/prefix.sha256" "$OUT/refine" 266 280 288
python3 -B test/check_line_resolution.py "$OUT/refine" "$p/h2_stages.csv" | cmp - "$p/resolution.csv"
node test/explorer_acoustics.cjs "${PUBLIC}?run=run60&view=line-step" "$p/acoustics.csv"
```
