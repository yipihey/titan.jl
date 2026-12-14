# Continuous H₂ prediction trials during rapid collapse

Start from the published Run 57 checkpoint at step 175. Integrate
six consecutive TR-BDF2 steps, keeping the evolving state, controller
and workspaces in each replay. The [driver](../../../../scripts/cloud_line_sequence.jl)
passes no timestep cap or target. Both trials reach all six original
two-part clocks through 181 without rejection. The interval is 26.747 yr.
The trials are separate numerical experiments on solver 5d4b1b2d.
Neither result enters the continuous Run 57 calculation on 900a318f.

## Measured costs and sensitivity

| Method | Coupling tolerance | Transfers | Newton | GMRES | Timed seconds | Signed imbalance (erg) |
|---|---:|---:|---:|---:|---:|---:|
| Original Picard | 1e−6 | 193 | 621 | 22,090 | 931.6 | +7.01970e40 |
| Secant | 1e−6 | 141 | 484 | 17,089 | 741.1 | +7.02581e40 |
| Secant | 1e−7 | 156 | 498 | 17,584 | 775.4 | +7.02140e40 |

Time excludes step 176 from all measurements because the first
replay step compiles code. The iteration counts and energy totals
include all six steps. Run 57 reused a previously cached field at
176. Both replays started cold. The warm five steps report zero
compilation time in each replay. The first trial reduced timed
work by 20.4% on a shared host. It allocated 29.34 GB cumulatively
during these five steps. Peak resident memory including compilation
was 6.53 GB. The tighter trial allocated 30.24 GB and peaked at
6.52 GB. These large cumulative allocations warrant profiling.

The [original history](../opaque/solver.csv) continues [here](solver.csv).
The signed totals use the [original ledger](../opaque/conservation.csv)
and its [continuation](conservation.csv). The [standard replay](sequence/sequence.csv)
made 98 predictions, the [tighter replay](tighter/sequence.csv) made
113. Each stage must finish with a gas solve using unmixed coefficients.
The largest of the relative and thermal closure errors over 12 stages
was [5.37e−7](sequence/closure.csv) and [5.06e−8](tighter/closure.csv),
respectively. The tighter experiment changes just this tolerance by
one decade to measure sensitivity. The gas convergence and formal line
transfer criteria are unchanged.

| Maximum difference from original | Secant | Tighter secant |
|---|---:|---:|
| Temperature (K) | 8.91e−4 | 5.10e−4 |
| Face speed (cm/s) | 0.0230 | 0.0103 |
| Relative density | 7.29e−7 | 4.40e−7 |
| Absolute chemistry fraction | 1.90e−8 | 1.21e−8 |
| Absolute H₂ level population fraction | 1.41e−7 | 7.99e−8 |

The [checkpoint comparison](comparison.csv) covers all shells and all
six endpoints. The original escaped energy was 1.18037412435e45 erg.
The replay changes relative to that total were +4.12e−8 and +1.23e−8.
The total energy discrepancy increased in both trials. The tighter
trial is closer on these aggregate measures. The Picard trajectory is
a numerical reference. Agreement cannot establish absolute physical
accuracy. The [angular refinement](../opaque/README.md) has a much
larger effect on instantaneous line power at fixed gas state.

## Reproduce

Use the [original Run 57 inputs](../README.md), a fresh OUT, the
original TABLES and SOLVER at 5d4b1b2d. Use the verification checkout
for all commands. Julia 1.12.6 must match the recorded runtime.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
mkdir "$OUT"
d=docs/verification/z19-density
f="$d/sequence"
PIN="$OUT/through181"
python3 -B scripts/cloud_prefix.py "$RUN" 181 "$PIN" --extend
cat "$d"/{startup,continuation,crossing,origin,fallback,thermo,molecular,iteration,opaque,sequence}/prefix.sha256 | cmp - "$PIN/prefix.sha256"
for mode in sequence tighter
do
  tol=1e-6
  if test "$mode" = tighter; then tol=1e-7; fi
  julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
    scripts/cloud_line_sequence.jl "$TABLES" "$RUN" "$PIN/prefix.sha256" "$OUT/$mode" 176 181 secant "$tol"
  cmp "$f/$mode/config.toml" "$OUT/$mode/config.toml"
  cmp "$f/$mode/closure.csv" "$OUT/$mode/closure.csv"
  cut -d, -f1-25 "$f/$mode/sequence.csv" > "$OUT/states.csv"
  cut -d, -f1-25 "$OUT/$mode/sequence.csv" | cmp - "$OUT/states.csv"
done
python3 -B test/check_line_sequence.py "$RUN" "$PIN" 176 181 "$OUT/sequence" "$OUT/tighter" | cmp - "$f/comparison.csv"
python3 -B scripts/cloud_prefix.py "$RUN" 181 "$PIN"
```

The independent check reads HDF5 datasets with h5dump. It compares
settings, grid, clocks and maximum differences and reconstructs
integrated line energies from the stage powers. Timing and memory
are excluded from exact comparisons.
