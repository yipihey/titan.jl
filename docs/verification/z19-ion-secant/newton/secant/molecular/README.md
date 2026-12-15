# Predicting timestep reductions from H₂ changes in Run 63

**Keep this predictor experimental.** The two short replays remove
all four retries and reduce total linear work by 35% at equal
physical times. A longer replay reduces retries and timestep
reversals but requires more accepted steps and line transfers.
It leaves total linear work nearly unchanged. Keep the original
controller for the managed run.

## Two selected intervals

| Original clocks | Error retries | Steps | Accepted Newton | All GMRES | Line transfers | Δt reversals |
|---|---:|---:|---:|---:|---:|---:|
| [293 to 297](297/summary.csv) | 2 → 0 | 4 → 5 | 59 → 67 | 364 → 248 | 32 → 25 | 2 → 0 |
| [322 to 326](326/summary.csv) | 2 → 0 | 4 → 4 | 49 → 49 | 330 → 205 | 32 → 20 | 2 → 2 |

Reversals include the transition from the anchor and exclude
a final step forced by the comparison clock. The [first
trial](297/sequence.csv) advances 16,866.456 s. Its last 282.865 s
step is just for synchronization. The [second](326/sequence.csv)
advances 3,736.688 s and ends with a forced 584.267 s step.
There were no Newton failures. The reduction in GMRES work comes
despite an increase in total accepted Newton iterations.

* [Rising H₂](297/molecular.csv). At 293 the central shell
  gives a 5,749 s cap while shell 14 alone gives 5,818 s.
  Both shorten the 7,394 s request. The acceleration term for
  shell 14 is 0.06724 compared with 0.00338 for the linear
  abundance term. Shell 14 sets each subsequent cap. The center
  changes the first limit by only 1.2% compared with shell 14.
* [Falling H₂](326/molecular.csv). Shell 15 sets every limit.
  The first cap is 1,134 s compared with the original 2,007 s.
  The affine term accounts for the entire estimate at this shell
  throughout the trial. After trial step 324 the original
  controller already asks for less than the molecular limit.

The [first endpoint](297/fields.csv) differs from the original
by at most 0.653 K, 0.0126% in pointwise density and 4.27 × 10⁻⁵
in absolute H₂ fraction. For the [second](326/fields.csv)
the corresponding differences are 0.490 K, 0.00199% and
1.16 × 10⁻⁶. These measure sensitivity to timestep choice.
The sum of absolute energy imbalances divided by total escaped
line energy changes from 1.80 to 3.74 parts per million in the
first interval and from 21.96 to 16.30 in the second. The
separate absolute continuum residual also grows in the first
and falls in the second. No refined reference for the second
interval is included here.

## Temporal refinement at the clock of 297

The [control and subdivisions](refinement/check.csv) land on all
four original clocks. The full-step replay reproduced every
checkpoint. The half and quarter runs required eight and sixteen
steps, respectively. Neither had retries. The table gives maximum
absolute differences across the profile except for density, where
it gives the maximum pointwise fractional difference.

| Compared with quarter steps | ρ (%) | T (K) | Radial speed (cm/s) | Convective speed (cm/s) | H₂ fraction |
|---|---:|---:|---:|---:|---:|
| [Original](refinement/quarter-original.csv) | 0.09927 | 8.679 | 348.3 | 65.00 | 0.0002655 |
| [Molecular cap](refinement/quarter-capped.csv) | 0.10039 | 8.302 | 464.3 | 66.10 | 0.0002849 |
| [Half steps](refinement/quarter-half.csv) | 0.01989 | 1.725 | 66.5 | 13.71 | 0.0000527 |

The cap improves maximum absolute temperature agreement and
worsens the other four measures. The largest *fractional*
temperature difference grows from 0.0704% to 0.0758%. The
[original](refinement/half-original.csv) and
[trial](refinement/half-capped.csv) show the same ranking
against half steps. The half-to-quarter differences are about
one fourth of the original-to-half differences, consistent with
second-order convergence over this short window. The quarter
solution still has finite temporal and spatial error. The sum of
absolute energy imbalances increases from 5.79 × 10³⁴ to
1.10 × 10³⁵ to 3.86 × 10³⁵ erg through refinement, so closer
profiles alone do not establish energy convergence.

## Later steps 357–399

The [43 accepted steps](later/solver.csv) include four error
rejections and no Newton rejections. The recorded [accepted
stages](later/h2_stages.csv) used 2,842 of 3,164 GMRES iterations.
The remaining 322 are visible separately in the explorer. All
[radiation midpoint checks](later/radiation_midpoints.csv) passed.

* Neither physical bound in `5c940226` would shorten any
  [outgoing proposal](later/limits.csv). Its [Newton growth
  limits](later/bounds.csv) would leave 35 of 38 eligible
  decisions unchanged. The remaining three could shorten or
  stay unchanged depending on the unrecorded Cauchy flag.
  Among the four proposals followed by retries, only the one
  after 368 could shorten. See the [earlier screen](../../../timesteps/screen/README.md)
  for eligibility and interpretation.
* The [affine term alone](later/affine.csv) would shorten
  eight incoming proposals. Three precede an error rejection
  (369, 386, 388). Five were originally accepted on the first
  attempt. It misses 361. This screen lacks the TR-stage
  abundance needed to evaluate acceleration. A shorter proposal
  does not guarantee acceptance. Each comparison uses the saved
  state before the proposal, with no information from the
  subsequent step used to choose the cap.

### Advancing both trajectories by 748,106.399 s

The [paired results](399/summary.csv) use the original solver and
a common checkpoint at 356. The independent replay terminates at
the exact two-part time of 399. The [molecular limit](399/molecular.csv)
shortens 12 incoming proposals, eight in shell 17 and four in
shell 18. The only error retry is at trial step 392, where the
predicted limit exceeded the requested duration.

| Measure | Original | Molecular |
|---|---:|---:|
| Error retries | 4 | 1 |
| Accepted steps | 43 | 49 |
| Newton iterations in accepted attempts | 571 | 636 |
| GMRES including retries | 3,164 | 3,167 |
| Line transfers | 239 | 251 |
| Largest free timestep drop | 64.3% | 47.9% |
| Free timestep reversals | 18 | 13 |
| Recorded step time (s) | 1,228.5 | 1,311.9 |

The [last three steps](399/sequence.csv) cover 26,417.483 s and
use 165 GMRES iterations and 15 transfers. The remaining time
could not be represented by a single Float64 duration reaching
both clock parts. The offline comparison bisected it twice.
These steps count toward cost and energy, but the variation
statistics end before this forced sequence. A small difference
in work is sensitive to how the comparison time is reached.
Timings were obtained under different machine loads.

The [matched endpoint](399/fields.csv) differs by at most 9.19 K,
0.237% in pointwise density and 0.001657 in absolute H₂ fraction.
The maximum H₂ difference is in shell 19. The summed absolute
energy imbalance decreases from 1.38 × 10³⁶ to 1.29 × 10³⁶ erg.
These are sensitivity checks. Neither path provides a converged
reference. The small change in total linear work and the extra
transfers do not justify a new controller rule.

## Subsequent steps 400–452

The next [53 steps](452/solver.csv) advance 26.38 physical days
in 31.08 minutes of recorded step time. Accepted Newton counts
stay between 12 and 15. All eight retries are error rejections.
The [accepted stages](452/h2_stages.csv) account for 3,897 of
4,569 GMRES iterations. The [midpoint checks](452/radiation_midpoints.csv)
never triggered a retry.

* Neither [additional physical limit](452/limits.csv) from
  `5c940226` binds. Of 44 [eligible growth decisions](452/bounds.csv),
  38 would remain unchanged. Six could shorten depending on
  the Cauchy flag. Only step 401 precedes a retry among those six.
* The [affine term](452/affine.csv) flags five of eight rejected
  proposals plus three first-attempt acceptances. The limiting shell
  in those eight flagged proposals moves from 19 to 21. Actual
  savings require a separate replay.

## What changed in the replay

The [rejected attempts](../../../timesteps/winners.csv) show that the
largest normalized curvature can be in H₂ even with the other fields
below the acceptance threshold. The fraction increases in shell 14
before the first pair of rejections. It falls in shell 15 before the
second pair. The trial asks whether the *preceding accepted* step can
identify both types of change. These windows were selected after
seeing the failures. They are insufficient to estimate performance
over the whole trajectory.

For one shell let x be the H₂ abundance and z = ln(x + 0.05).
The offset and the scale (1 − γ)/(3 rtol) come from the solver's
[error estimate](../../../../../../src/solver/ErrorControl.jl).
Use the start, TR stage at γ = 2 − √2 and endpoint, with the
accepted step duration h as the time unit.

* If x continues at the last secant rate, the magnitude of half
  the second derivative of z at the endpoint is
  A = ½ [(x₁ − x₀)/(x₁ + 0.05)]². A linear extrapolation of x
  can miss a rapidly accelerating front.
* Let C = (z₁ − zγ)/(1 − γ) − (zγ − z₀)/γ. This is the
  quadratic coefficient interpolating the three values. Its
  endpoint slope is v = z₁ − z₀ + C. When both slopes have
  the same sign and the second is larger in magnitude, estimate
  B = |C| [v/(z₁ − z₀)]². This assumes curvature scales with
  the square of the local rate. Set B to zero otherwise to avoid
  extrapolating through a reversal or extrapolating deceleration
  as acceleration.

Take E as the largest scaled max(A,B) over all shells. Using
full weight everywhere makes this a conservative proposal even
where Titan downweights the core. With E > 0 the external limit
is 0.9 h / √E, bounded below by the solver minimum. The safety
factor and square root follow the existing quadratic controller.
The limit can only shorten the normal proposal. This is a
heuristic, with no change to the gas or radiation equations,
residual tests, accepted error threshold or persisted controller.

The step before each interval is replayed to reproduce the anchor
exactly, including the controller. The trial then lands on the
original two-part final clock. Work includes all retries after
the anchor. The last step can be shortened solely to meet the
target. The Python check reads the TR and endpoint states to
reconstruct the winning shell, both estimates and each cap. The
TR output is scratch data with the initial clock of the step.
Only the trial endpoints could represent accepted states.

## Reproduction

Use a fresh output directory, the [Run 63 setup](../README.md)
and the pinned solver checkout. Timing, compilation, memory and
allocation measurements can vary.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S")
p=docs/verification/z19-ion-secant/newton/secant/molecular
d="$OUT/through327"
python3 -B scripts/cloud_prefix.py "$Y" 327 "$d" --extend
cmp "$p/../../../timesteps/prefix.sha256" "$d/prefix.sha256"
python3 -B test/test_collapse_window.py
"${j[@]}" test/test_h2_proposal.jl
for stop in 297 326
do
  start=$((stop-4))
  o="$OUT/molecular$stop"
  "${j[@]}" scripts/cloud_collapse_window.jl "$TABLES" "$Y" "$d/prefix.sha256" "$o" "$start" "$stop" --molecular
  python3 -B scripts/compare_projection_window.py "$Y" "$d" "$o" "$start" "$stop" "$o/check"
  for file in molecular sequence radiation
  do
    cmp "$p/$stop/$file.csv" "$o/$file.csv"
  done
  cmp "$p/$stop/fields.csv" "$o/check/fields.csv"
done
```

For the rising abundance interval, reproduce every original step
and subdivide each accepted duration in half and in quarters.

```bash
o="$OUT/finer297"
"${j[@]}" scripts/cloud_retry_window.jl "$TABLES" "$Y" "$d/prefix.sha256" "$o" 293 297 1 2 4 --native-series
python3 -B test/check_cloud_window.py "$Y" "$d/prefix.sha256" "$o" 293
python3 -B scripts/compare_cloud_window.py "$Y" "$d/prefix.sha256" "$o" 293 297 1 2 4 | cmp - "$p/refinement/check.csv"
lastfile() { printf "%s/trial-%s.h5" "$1" "$(tail -1 "$1/sequence.csv"|cut -d, -f1)"; }
half=$(lastfile "$o/bins-2")
quarter=$(lastfile "$o/bins-4")
for name in original capped half
do
  case "$name" in
    original) other="$Y/ck/ck_000000297.h5" ;;
    capped) other=$(lastfile "$OUT/molecular297") ;;
    half) other=$half ;;
  esac
  if [ "$name" != half ]
  then
    python3 -B scripts/compare_cloud_states.py "$half" "$other" | cmp - "$p/refinement/half-$name.csv"
  fi
  python3 -B scripts/compare_cloud_states.py "$quarter" "$other" | cmp - "$p/refinement/quarter-$name.csv"
done
```

To repeat the shell-specific calculation at each anchor and the
later screen, use the same shell environment.

```bash
PYTHONPATH=scripts python3 -B - "$OUT" "$Y" <<'PY'
from pathlib import Path
import math, sys
from cloud_boundary_work import records
from compare_cloud_states import read
from compare_cloud_window import molecular_terms
for stop,shell in [(297,14),(326,15)]:
    trial=Path(sys.argv[1])/f"molecular{stop}"
    k=stop-4
    def x(path):
        return read(path,precise=True)[2]["x_chem_2"][shell-1]
    before=x(Path(sys.argv[2])/"ck"/f"ck_{k-1:09d}.h5")
    mid=x(trial/f"midpoint-{k}.h5")
    after=x(trial/f"trial-{k}.h5")
    e,a,b=molecular_terms(before,mid,after,.005)
    dt=float(next(records(trial/"sequence.csv"))["dt_s"])
    print(k,shell,before,mid,after,a,b,e,dt*(.9/math.sqrt(e)))
PY
d="$OUT/through399"
python3 -B scripts/cloud_prefix.py "$Y" 399 "$d" --extend
cmp "$d/prefix.sha256" "$p/later/prefix.sha256"
python3 -B scripts/cloud_h2_screen.py "$Y" "$d" 357 399 | cmp - "$p/later/affine.csv"
python3 -B scripts/cloud_step_limits.py "$Y" "$d" 357 399 > "$d/limits.csv"
cmp "$d/limits.csv" "$p/later/limits.csv"
python3 -B test/check_step_growth.py "$d" --bounds | awk -F, 'NR==1 || $1>=357' | cmp - "$p/later/bounds.csv"
for file in solver h2_stages radiation_midpoints
do
  awk -F, 'NR==1 || $1>=357' "$d/$file.csv" | cmp - "$p/later/$file.csv"
done
o="$OUT/molecular399"
"${j[@]}" scripts/cloud_collapse_window.jl "$TABLES" "$Y" "$d/prefix.sha256" "$o" 356 399 --molecular
python3 -B scripts/compare_projection_window.py "$Y" "$d" "$o" 356 399 "$o/check"
for file in molecular sequence radiation
do
  cmp "$p/399/$file.csv" "$o/$file.csv"
done
cmp "$p/399/fields.csv" "$o/check/fields.csv"
d="$OUT/through452"
python3 -B scripts/cloud_prefix.py "$Y" 452 "$d" --extend
cat "$p/later/prefix.sha256" "$p/452/extension.sha256" | cmp - "$d/prefix.sha256"
python3 -B scripts/cloud_h2_screen.py "$Y" "$d" 400 452 | cmp - "$p/452/affine.csv"
python3 -B scripts/cloud_step_limits.py "$Y" "$d" 400 452 > "$d/limits.csv"
cmp "$d/limits.csv" "$p/452/limits.csv"
python3 -B test/check_step_growth.py "$d" --bounds | cmp - "$p/452/bounds.csv"
for file in solver h2_stages radiation_midpoints
do
  awk -F, 'NR==1 || $1>=400' "$d/$file.csv" | cmp - "$p/452/$file.csv"
done
```
