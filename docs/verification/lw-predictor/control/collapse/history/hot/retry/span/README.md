# Run 96 infrared recovery and the late timestep drop

These are two independent tests. Only the first uses the experimental
correction. Neither replaces any checkpoint in the continuous run.

## A longer test of the gas energy correction

Starting from checkpoint 633, the [prior test](../README.md) offered
a diagonal infrared (IR, group 1) correction only after the gas check
failed. Here the same trial advances freely for 11,564.108057 s with
a single cap at the time of reference step 645. Both clock words match.
The proposal uses the existing slope, a two-word energy update and the
original eligible shells. It rechecks the gas, coupled merit, convection
and residual and retains the standard fallback. All tolerances and
physical terms are unchanged.

| [Work and budgets](cost.csv) | Original | Recovery |
|---|---:|---:|
| Accepted steps | 12 | 6 |
| Retries | 3 | 0 |
| GMRES iterations including retries | 1,140 | 331 |
| Integrated absolute radiation residual (erg) | 5.032e37 | 2.824e37 |
| Peak shell residual integral / stored radiation energy | 31.37 | 25.76 |
| Sum of absolute energy imbalances (erg) | 4.195e35 | 1.518e35 |
| Escaped molecular line energy (erg) | 2.281069e40 | 2.281069e40 |

This saves 71% of the linear iterations. Compilation and the changed
step schedule preclude a direct translation to wall time. All six
[recomputed time estimates](curvature.csv) match, with He⁺ in shells
6 or 7 setting the error. [Angular integration](angles.csv) found no
negative directional energies and relative discrepancies below 4.34e-12.

At the [matched time](windows.csv) the largest [profile differences](profiles.csv)
are 0.4224 K in temperature near 29,434 K, 8.94e-5 of peak density
and 2.15e-5 in molecular fraction. The IR flux difference peaks at face
index 32 at 0.1053% of the reference peak. This single comparison
does not resolve the 3.14% sensitivity to finer timesteps in the
shorter test. The large shell ratios also warrant further checks.

## Independent native replays at steps 674 and 675

Replaying each step separately from its original predecessor reproduced
the stored state. The first attempt at step 674 failed in Newton at
572.39 s after 28 updates, before a time estimate was available.
The [remaining estimates](late-estimates.csv) show four rejections
from IR energy in shell 32. The acceptance limit is 1.2.

| Step duration (s) | Shell | IR error | IR weight | Error before weight |
|---:|---:|---:|---:|---:|
| 286.193 | 32 | 1.235 | 0.483 | 2.559 |
| 200.335 | 32 | 3.089 | 0.691 | 4.472 |
| 91.187 | 32 | 6.817 | 1 | 6.817 |
| 27.941 | 32 | 2.949 | 1 | 2.949 |
| 13.016 | 31 | 0.979 | 1 | 0.979 |
| 11.842 (step 675) | 32 | 0.740 | 1 | 0.740 |

Removing the weight from the recorded error still gives an initial rise.
Check the angular histories and stage values on finer time and space
grids across shells 31–32 before changing the controller.

The largest Lyman–Werner (LW) error was 5.86e-9. Removing it leaves
every time decision unchanged. Across [both steps](late-steps.csv)
there was no update or residual failure attributable solely to LW.
At step 674 the maximum shielded forward dissociation exposure was
3.86e-9. Fifteen shells exceeded the 10,000 K fit range. Within the
range the maximum was 6.09e-17.

In the [frozen endpoint test](late-heating.csv) a one part per million
LW perturbation changed peak forward exposure by 3.86e-15. In shell
1 the absolute change in net heating summed over groups, multiplied
by the step duration and divided by sound speed squared, reached 1.62
through absorption. This is a sensitivity test with other fields held
fixed. It cannot predict the coupled temperature response. A future
accuracy budget must cover energy and momentum as well as chemistry.
Keep full LW checks in the solver.

## Reproduce

From the verification checkout, use Bash and Python 3.11 with the HDF5
tools. Verify [the archive](trials.tar.xz) and regenerate the summaries.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/lw-predictor/control/collapse/history/hot/retry/span
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/trials.tar.xz" -C "$w"
(cd "$w/span/r96" && shasum -a 256 -c pin/prefix.sha256)
python3 -B test/check_lw_ir_retry.py "$w/span" "$w/check" --recovery-stop 645
for f in windows cost profiles angles; do cmp "$p/$f.csv" "$w/check/$f.csv"; done
python3 -B test/check_lw_limits.py "$w/cliff" "$w/late" "$w/cliff/observe"
python3 -B test/check_lw_components.py "$w/cliff/r96" "$w/cliff/observe" "$w/late/heating.csv"
python3 -B test/check_lw_roundoff.py "$w/cliff/observe/errors.csv" "$w/late/roundoff.csv"
for f in steps estimates roundoff heating; do cmp "$p/late-$f.csv" "$w/late/$f.csv"; done
```

For fresh replays in the same shell, set X to a clean precompiled solver
checkout at `6607545c565d626c57a2536a90d3b4e5048c1388` and LIT to
the pinned H₂ and CIA data directory used in the [prior test](../README.md).
Use Julia 1.12.6. Timing measurements are excluded from the comparisons.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
cmd=(julia --startup-file=no --project="$X" --compiled-modules=existing -t1)
mkdir "$w/new"
cp -R "$w/span/r96" "$w/new/r96"
r="$w/new/r96"
"${cmd[@]}" -e '
    include("test/continuum_trial.jl")
    @assert Base.isprecompiled(Base.PkgId(Titan))
    install_trial(;ir=true,recovery=true)
    refine_window(ARGS...,633,645,45,[1];control=false,final_only=true,
                  radiation_budget=true,observe_step=save_stage)
' "$LIT" "$r" "$w/new/recovery"
python3 -B test/check_lw_ir_retry.py "$w/new" "$w/again" --recovery-stop 645
"${cmd[@]}" test/lw_retry_curvature.jl "$LIT" "$r" "$w/new/recovery/bins-1" "$w/again/curvature.csv"
for f in cost profiles angles windows curvature; do cmp "$p/$f.csv" "$w/again/$f.csv"; done
r="$w/cliff/r96"
cases=("$r" r96 674 "$r" r96 675)
"${cmd[@]}" test/lw_limits.jl "$LIT" "$w/observe" "${cases[@]}"
"${cmd[@]}" -O1 test/lw_hold.jl "$LIT" "$w/observe/hold.csv" "${cases[@]}"
"${cmd[@]}" -O1 test/lw_exchange_components.jl "$LIT" "$r" "$w/observe/components.csv" 674 675
diff -r "$w/cliff/observe" "$w/observe"
```
