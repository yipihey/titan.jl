# Predicting H₂ cooling over four recorded intervals

[Work and energy](work.csv) · [Shell comparisons](profiles.csv) · [Inputs and trials](series.tar.xz)

Predicting the first endpoint field from the start and the converged
trapezoidal midpoint saved 16 formal transfers in eight warm substeps.
Both paths used the [same tighter closure](../README.md) of 10⁻⁷.
All Lyman–Werner tolerances, gas equations and timestep tests stayed
fixed. This experiment concerns molecular line cooling.

Start each path at Run 96 checkpoint 311. Both reproduce their earlier
independent solve of step 312 exactly. This first interval warms the
solver and is excluded from the following work and energy totals.
Divide each of steps 313–316 into two intervals at common physical
times. Both paths cover 1.37491 × 10⁹ s with no rejections, no compiler
time recorded and eight exact reuses of the last formal field. Restart
from each penultimate trial checkpoint in a new workspace and verify
the final checkpoint data exactly. No part of this experiment supplies
a restart for the live simulation.

| Quantity | Secant | Midpoint prediction with secant |
|---|---:|---:|
| Formal transfers | 104 | 88 |
| Newton updates | 199 | 180 |
| GMRES iterations | 775 | 708 |
| Wall time in seconds | 258.56 | 224.68 |
| Cumulative allocation in GB | 4.82 | 4.45 |
| Escaped H₂ energy in erg | 6.755729896 × 10⁴⁴ | 6.755729903 × 10⁴⁴ |
| Escaped minus held H₂ energy in erg | −1.904 × 10³⁶ | −8.534 × 10³⁵ |
| Signed total energy imbalance in erg | −1.743 × 10³⁶ | −6.402 × 10³⁵ |
| Sum of absolute imbalances / escaped H₂ energy | 2.58 × 10⁻⁹ | 1.06 × 10⁻⁹ |
| Sum of peak shielded LW exposures | 1.66 × 10⁻¹³ | 1.66 × 10⁻¹³ |

The 13.1% reduction in elapsed time is one concurrent, one-thread
comparison per method. Allocations count cumulative bytes, including
temporary objects. Independent work counts give a more portable
comparison. Neither the signed line gap nor its improvement is a
general error bound. The absolute continuum residual sum increases
from 6.82 to 7.07 × 10³³ erg.

Across all nine matched trial endpoints, the largest temperature
difference is 3.07 × 10⁻⁶ K or less, the largest fractional density
difference is below 3.88 × 10⁻¹⁰ and the absolute difference in
fraction of hydrogen bound in H₂ stays below 9.94 × 10⁻¹¹.
The original step 316 differs from these refined trials by up to
0.01584 K and 5.86 × 10⁻⁵ in H₂ fraction. That comparison changes
both timestep and line tolerance. It cannot separate their errors.
Keep the predictor experimental pending tests in other regimes.

## Integrated solver

With the solver option in `2c52f4c494a3ab910036167248af42a3a9b7c8ad`,
both methods reproduce all nine prototype states exactly, including
the two-part clock, populations and controller. The checks compare
the state separately from the configuration, which now names the
prediction method explicitly. The sequence and radiation CSVs match
byte for byte on both the continuous and restarted paths. The compiled
solver uses no verification hooks.

The [second timing sample](integrated.csv) gives 247.74 s for secant
and 217.87 s with prediction, a 12.1% reduction over the eight warm
substeps. Cumulative allocations decrease from 4.82 to 4.42 GB.
Process peak resident memory including startup was 3.18 and 3.10 GB.
These memory figures include Julia. No steady-state memory saving
can be inferred from two process peaks.

## Reproduce

Use Python 3.11+ and the HDF5 command line tools. Extract archives
into separate directories because both contain restart experiments.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/z19-wide/three-body/hd-cycle/join/intersection/results/start/coupling/seed/tight/series
work=$(mktemp -d)
(cd "$p" && shasum -a 256 -c series.sha256)
(cd "$p/../.." && shasum -a 256 -c seed.sha256)
mkdir "$work/reference"
tar -xJf "$p/../../seed.tar.xz" -C "$work/reference"
tar -xJf "$p/series.tar.xz" -C "$work"
python3 -B test/check_line_seed_series.py "$work" "$work/reference" "$work/check"
for f in work profiles; do cmp "$p/$f.csv" "$work/check/$f.csv"; done
```

To regenerate, use precompiled Julia 1.12.6 with X pointing to solver
`6607545c565d626c57a2536a90d3b4e5048c1388` and LIT to its verified
H₂ and CIA input directory. Timings and allocations will vary.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
dir=$(mktemp -d)
cp -R "$work/r96" "$dir/r96"
for mode in native mid; do
    julia --startup-file=no -t1 --compiled-modules=existing --project="$X" \
        test/line_seed_window.jl "$LIT" "$dir/r96" "$dir/$mode" 312 "$mode" 10 316
done
python3 -B test/check_line_seed_series.py "$dir" "$work/reference" "$dir/check"
cmp "$p/profiles.csv" "$dir/check/profiles.csv"
```

Run the integrated check with IP pointing to the instantiated solver
revision above. Use the extracted archive, LIT and thread settings
from the preceding commands.

```bash
julia --startup-file=no -t1 --project="$IP" -e 'using Titan'
for mode in native mid; do
    julia --startup-file=no -t1 --compiled-modules=existing --project="$IP" \
        test/line_seed_integrated.jl "$LIT" "$work" "$work/integrated-$mode" "$mode"
done
```

## Cold start and managed restart

In a 12-zone cloud the first three steps converge on the first
refresh at both stages, so the optional predictor stays inactive.
The uninterrupted and resumed runs agree across all four checkpoint
files and both physics ledgers. Resuming costs one extra formal sweep
on step 3 because a new process starts without a cache. Compare states
and budgets directly. The work counters depend on the cache.

Run in the same shell with the integrated solver and verified tables.

```bash
cd "$IP"
args=(--nz 12 --every 1 --snap 1 --h2-tables "$LIT" --h2-tol 1e-7 --h2-iteration midpoint_secant)
bin/titan run eulerian --out "$work/split" --steps 2 "${args[@]}"
bin/titan status "$work/split"
bin/titan resume "$work/split" --steps 1 --every 1 --snap 1 --h2-tables "$LIT"
bin/titan run eulerian --out "$work/full" --steps 3 "${args[@]}"
for file in "$work/full/ck/"*.h5; do
    h5diff -q "$file" "$work/split/ck/${file##*/}"
done
for file in h2_stages.csv conservation.csv; do
    cmp "$work/full/$file" "$work/split/$file"
done
```

The integrated solver also passed the smoke, H₂ transfer, workflow,
solver and production (D1–D4) suites. The two table-dependent tests
passed 53 field-reuse and 46 implicit stage assertions. The Python
supervisor suite passed all 18 tests. The production suite exercises
the standard solver configuration. The archived dense cloud and the
cold restart above exercise the new option explicitly.

```bash
python3 -B -m unittest discover -s test -p 'test_supervisor.py'
for tier in smoke h2 workflow solver production; do bin/titan test "$tier"; done
for name in test_h2_reuse test_h2_stages; do
    julia --startup-file=no --project=. -t1 --compiled-modules=existing -O1 "test/$name.jl" "$LIT"
done
```
