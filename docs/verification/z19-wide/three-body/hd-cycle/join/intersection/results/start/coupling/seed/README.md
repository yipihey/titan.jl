# Starting the H₂ line solve at the TR-BDF2 endpoint

[Work](cost.csv) · [State changes](changes.csv) · [Time refinement](refinement.csv) · [Profiles](profiles.csv) · [Trials](seed.tar.xz)

With [tenfold tighter closure](tight/README.md) the four-step
prediction used 37 transfers against 46 in the equally tight control.
Its energy imbalance fell by a factor of 79 from the initial trial.

Run 96 at [step 312](../README.md) spends most of its gas solves
reconciling cooling with line transport. These are molecular line
transfers, separate from LW photodissociation. The following trials
start from the same checkpoint 311. They cover 385,669,830.4813816 s
on the 101-shell grid. Each trajectory starts with an empty cache.
The control matches the archived checkpoint, including controller
state. It charges one extra transfer to initialize that cache.

## Choosing the initial field

Use the formal solutions at the start and the converged TR midpoint
of the same attempted step. Let p = (2 − √2)/2 be the time fraction of
that midpoint. Predict the endpoint field with

    F_guess = F(p) + ((1 − p)/p) (F(p) − F(0)).

The secant helper applies this to the escape factor, mean intensity
and continuum absorption per unit mass. It keeps the latest density
and ortho estimate. A failed admissibility check falls back to a
transfer from the TR end state. A prediction can never close a stage.
The solver must update the gas with a freshly calculated field and
pass both the local thermal and shell power checks after another
transfer. No previous step supplies extrapolation history.

In cost.csv the labels give field, history depth and tightening factor.
The native control starts the endpoint with a transfer at the TR end.
The tr variant extrapolates from that transfer with p = 2 − √2. The
mid variant saves that transfer. Depth one uses the existing secant
iteration, depth two also tries two previous defects in a least squares
fit. Factor 1 uses the configured 10⁻⁶ line tolerance, factors 10 and
100 divide it by the indicated number.

The first endpoint thermal defect fell from 0.00401 to 0.000225 with
mid. The midpoint iteration records matched the control exactly.
At the full step, the largest temperature differences from the native
10⁻⁸ trial were 1.59 × 10⁻⁵ K for the ordinary control and 3.78 × 10⁻⁶ K
for mid. Tightening both approaches to 10⁻⁸ reduced their difference
to 1.48 × 10⁻⁸ K. Adding history to mid saved another transfer but
increased the absolute energy imbalance per escaped line energy from
3.00 × 10⁻⁹ to 5.27 × 10⁻⁸. Retain depth one for further study.

## Refinement and continuation

In refinement.csv and profiles.csv the suffix is the number of time
intervals. Costs exclude the separate restart checks. Both methods
restart exactly after one half step, including the low clock word.
No replay rejected a step. All stage checks and both signed energy
integrals were independently checked from the iteration logs.

| Intervals | Method | Transfers | Newton | GMRES | Sum of absolute imbalances / escaped line energy |
|---:|---|---:|---:|---:|---:|
| 1 | native | 14 | 31 | 129 | 1.52 × 10⁻⁸ |
| 1 | mid | 12 | 26 | 108 | 3.00 × 10⁻⁹ |
| 2 | native | 23 | 44 | 164 | 5.21 × 10⁻⁸ |
| 2 | mid | 19 | 40 | 150 | 3.39 × 10⁻⁸ |
| 4 | native | 45 | 75 | 275 | 3.66 × 10⁻⁹ |
| 4 | mid | 29 | 59 | 215 | 2.14 × 10⁻⁷ |

The four-step comparison took 113.5 and 71.2 s with 1.92 and 1.48 GB
of cumulative allocations. Both processes had compiled during the
one-step run. These are individual samples on a shared machine.
At four steps the largest changes due to prediction were 0.000377 K
and 4.26 × 10⁻⁹ in hydrogen fraction bound in H₂. The native two to
four interval changes were 0.00616 K and 3.97 × 10⁻⁶ respectively.
The summed LW exposure using the larger endpoint rate on each
subinterval stayed below 4.67 × 10⁻¹⁴ for both methods. This uses
linear interpolation in rate and could miss a pulse.

**Keep this experiment offline.** At four intervals the mid endpoint
consistently closed on its second solve with relative power defects
of 7.04–7.70 × 10⁻⁷. The resulting energy error has a consistent sign.
It closely tracks escaped minus held line energy. The speed advantage
therefore depends partly on where the iterations stop. Test tighter
closure over longer trajectories before adopting the change. The
observer targets retry-free TR-BDF2 steps and makes no claim about
rejections, fallback integration or a hot stellar core.

## Reproduce

Use Python 3.11+ and the HDF5 command line tools in the verification
checkout. For Julia regeneration set X to the instantiated, precompiled
solver at `6607545c565d626c57a2536a90d3b4e5048c1388` and LIT to the H₂ and
CIA table directory used in the run. Use Julia 1.12.6 and a fresh work
directory. Timing and memory samples will vary.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/z19-wide/three-body/hd-cycle/join/intersection/results/start/coupling/seed
work=$(mktemp -d)
(cd "$p/.." && shasum -a 256 -c archive.sha256)
tar -xJf "$p/../stages.tar.xz" -C "$work"
root="$work/stages133/r96"
(cd "$p" && shasum -a 256 -c seed.sha256)
tar -xJf "$p/seed.tar.xz" -C "$work"
check_seed() {
    python3 -B test/check_line_seed.py "$root" 312 "$1/check" "$1/seed" "$1/tight"
    python3 -B test/check_line_seed_window.py "$root" 312 "$1" "$1/accuracy"
}
check_seed "$work"
for f in cost changes; do cmp "$p/$f.csv" "$work/check/$f.csv"; done
for f in refinement profiles; do cmp "$p/$f.csv" "$work/accuracy/$f.csv"; done
```

To generate independent output in the same shell, run

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
cmd=(julia --startup-file=no -t1 --compiled-modules=existing --project="$X")
dir=$(mktemp -d)
"${cmd[@]}" test/line_seed.jl "$LIT" "$root" "$dir/seed" 312 native-1-1 mid-1-1 tr-1-1 native-2-1 mid-2-1
"${cmd[@]}" test/line_seed.jl "$LIT" "$root" "$dir/tight" 312 native-1-10 native-1-100 mid-1-10 mid-1-100
for mode in native mid; do
    "${cmd[@]}" test/line_seed_window.jl "$LIT" "$root" "$dir/$mode" 312 "$mode"
done
check_seed "$dir"
cmp "$p/changes.csv" "$dir/check/changes.csv"
cmp "$p/profiles.csv" "$dir/accuracy/profiles.csv"
```
