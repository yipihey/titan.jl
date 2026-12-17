# Angular preconditioning during early accretion

[Uncapped work](free.csv) · [Uncapped profiles](free_profile.csv) ·
[Common-time work](work.csv) · [Common-time profiles](matched.csv) ·
[Selection](selection.csv) · [Rays](balance.csv) · [Restart](restart.csv) ·
[Surface mass](surface.csv) · [Support](support.csv)

The [conditional angular preconditioner](../README.md) saved linear
iterations during early accretion. The measured solver time increased.
Keep it experimental. The earlier 11% time saving in dense infall
cannot be assumed throughout a continuous calculation.

## Compare seven unconstrained steps first

Replay Run 98 from checkpoint 588, reproduce 589 exactly to warm
the caches and exclude it from timings. The central temperature
at 589 is 10,381 K. Use each solver's own timestep proposals until
the comparison cap first changes an interval. These are steps
590–596 in both histories.

| Quantity | Original | Adaptive |
|---|---:|---:|
| Physical seconds | 25506.239101471 | 25506.239101421 |
| Solver seconds | 129.28 | 134.91 |
| GMRES iterations | 369 | 294 |
| Newton iterations | 87 | 87 |
| H₂ transfers and reuses | 35 and 7 | 35 and 7 |
| Rejections | 0 | 0 |

Group 2 flux accounted for 94.6–97.9% of the squared weighted
residual after the first linear solve in each step. Yet the original
solver spent only 4.24 GMRES iterations per Newton iteration here.
The reduction to 3.38 left the number of Newton iterations and the
number of line transfers unchanged. The timings are single
measurements on a shared machine and include the trial's logging
of residual checks. They do not establish a systematic slowdown.

At step 596, the adaptive solution is 50.13 ns earlier. The largest
absolute differences are 5.01 × 10⁻⁹ K in temperature and 5.96 × 10⁻¹⁴
in H₂ fraction. The largest difference in IR flux is 1.14 × 10⁻¹⁴
of the Run 98 peak. The two clocks are recorded separately in
free_profile.csv. Reloading 593 with fresh workspaces reproduced
the adaptive state at 594, including its group decision, controller
and both clock words. As at 589, one additional transfer replaced
a cache reuse.

## Compare the exact same physical time

After 596 the proposal falls 51 ns short of the common time at
Run 98 step 597. The comparison driver splits the remaining interval
into two equal steps of 1519.728176227377 s to avoid a rounding-sized
last step. This is a scheduling constraint of the experiment.
The total costs for 28,545.69545 s are 147.78 solver seconds for
eight managed steps and 172.25 s for nine adaptive steps. The extra
step required five more H₂ transfers. All steps used TR-BDF2.
All attempted linear directions passed the direct residual test.

Adaptive step 598 reaches both clock words of Run 98 step 597. At
that time the largest temperature difference is 0.07586 K and
the absolute H₂ difference peaks at 1.08 × 10⁻⁶. The summed absolute
energy imbalance divided by gross H₂ escape is 4.37 × 10⁻⁶ in the
original and 5.34 × 10⁻⁶ in the trial. These measurements combine
the change of linear solver and the final step subdivision. They
cannot isolate the effect of either one. The adaptive states remain
separate from the managed solution.

## Why the selected mass drops

In Run 98 at step 596 the surface encloses 0.00119082 M☉ at
1.44638 R☉. At 597 it encloses 0.00083918 M☉ at 1.11705 R☉.
The sonic jump and selected edge each move inward by one face.
Using the [fixed-radius budget](../../../../../z19-wide/three-body/hd-cycle/join/intersection/results/start/continuous/accretion/README.md)
over the last interval gives

| Contribution | Mass (M☉) |
|---|---:|
| Gain at the previous fixed radius | +0.000031115 |
| Smaller selected radius | −0.000382758 |
| Change in reported surface mass | −0.000351644 |

All eight fixed-radius differences are positive. Net accumulation
at 1.44638 R☉ since 589 is 0.000265056 M☉. This measures the change
of enclosed gas mass, including any numerical error. At step 597
the first ten interior faces have speeds below 0.1 times the sound
speed. In units of the absolute gravity moment there, pressure
contributes +1.04582, advection −0.22832 and the net is −0.18785.
The central temperature is 12,926 K.

Run 97 temporarily yielded a core during step 680 to analyze the
surface. Omit its elapsed time from performance comparisons.
The production physics and solver tolerances were unchanged.

## Reproduce

Use the verification checkout with Bash, Python 3.11 or newer,
HDF5 command line tools and XZ. The [archive](cases.tar.xz)
contains managed and trial snapshots, the binary profile slice,
work logs and the restart. The surface analysis reads the managed
data alone. It independently checks the selected faces using both
limits of the stored Mach rounding error.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/infrared-recovery/cloud/infall/window/hot
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/cases.tar.xz" -C "$w"
python3 -B test/check_krylov_window.py --window 589 597 594 "$w" "$w/report"
python3 -B test/check_surface_history.py --slice "$w/reference" "$w/flow" 589 597
for f in selection work free free_profile balance matched restart; do
    cmp "$p/$f.csv" "$w/report/$f.csv"
done
for f in surface support; do cmp "$p/$f.csv" "$w/flow/$f.csv"; done
python3 -B -m unittest test_krylov_window test_accretion_window
```

For new measurements use the same [Run 98 environment](../../../README.md),
precompiled Julia 1.12.6 solver project J at `c65077b5`, and verified
table directory LIT. The comparison excludes wall time on fresh runs.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
u=$(mktemp -d)
julia --project="$J" --startup-file=no --compiled-modules=existing -t1 \
    test/cloud_krylov_window.jl "$LIT" "$w/reference" "$u/work" 589 597 594
cp -R "$w/reference" "$u/work/"
python3 -B test/check_krylov_window.py --window 589 597 594 "$u/work" "$u/report"
for f in selection free_profile balance matched restart; do
    cmp "$p/$f.csv" "$u/report/$f.csv"
done
diff <(cut -d, -f1-4,6- "$p/work.csv") <(cut -d, -f1-4,6- "$u/report/work.csv")
diff <(cut -d, -f1-4,6- "$p/free.csv") <(cut -d, -f1-4,6- "$u/report/free.csv")
# Optional new reference capture from Run 98
# python3 -B test/check_krylov_window.py --window 589 597 594 --capture "$R98" "$u/reference"
```
