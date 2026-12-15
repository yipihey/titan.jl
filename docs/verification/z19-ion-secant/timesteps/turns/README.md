# Would the growth controller in 5c940226 smooth Run 63?

Keep the current controller. On the same saved states, the replacement
would reverse the direction of timestep changes **more often**. This
is a screen of individual proposals. A sequence of different accepted
steps changes the physics, errors and solver work at later times.

The [coupled Run 66 experiment](../../characteristics/coupled/fluence/retries/README.md)
directly tests the new growth factors over a short interval with six
successive error retries. There the rule reduces linear work while
increasing the maximum temperature difference from a refined solution.

## Controller comparison

The [641 decisions](choices.csv) come from all 759 accepted steps.
Each has clean TR-BDF2 stage counts, no retries or extra line calls,
positive current and previous error estimates, a controller-limited
next proposal and an observed following step. The [calculator](../../../../../test/check_step_growth.py)
uses the largest stage sum. It permits either value of the missing
Cauchy flag if consistent with the saved proposal, using the
[replayed stages](../../newton/infrared/cliff/retries/README.md) at
625 and 740 to narrow those bounds.

A turn means the proposed change in duration has opposite sign to
the last accepted change. A hold counts as neither direction.
The [comparison](summary.csv) varies only the controller cap,
holding both recent accepted durations fixed. A larger proposal
could encounter a separate physical bound. Retry counts describe
the following **original** step, including failures of angular
admissibility after Newton convergence.

| New controller factor | Decisions | Following steps retried | Original turns | Proposed turns |
|---|---:|---:|---:|---:|
| Smaller | 107 | 22 | 2 | 55 |
| Larger | 21 | 0 | 0 | 0 |
| Unchanged | 403 | 59 | 162 | 162 |
| Missing flag affects classification | 110 | 11 | 59 | 53–64 |
| Total | 641 | 92 | 223 | 270–281 |

Of the 107 definite cuts, 85 precede first-attempt successes.
The smaller growth cap can switch directly from growth to shrinkage.
At large stage counts it can also allow a longer proposal by moving
the lower cap from 0.75 to 0.85. None of the 22 subsequent retries
in the definite-cut group involved a time-error rejection.
One step in the unchanged group had both kinds of retry.

## Which changes transfer?

* Use [guarded endpoint recovery](../../newton/infrared/recovery/solver/README.md)
  from solver `085e20cc`. Remember the effect of matrix sharing
  through all gas solves in the stage. Step 595 saved 75 GMRES
  iterations and three H₂ transfers with an identical accepted state.
  Keep the rejection of invalid radiation.
* The [physical limits](physical.csv) include every TR-BDF2 proposal
  shortened by either additional bound over steps 1–759. The only hit
  was compression at 276. At the [same physical time](../../newton/secant/surface/compression/README.md)
  this saved one retry and 28 of 299 GMRES iterations. One event gives
  little support for general temperature, column or density thresholds.
* Diagnose repeated line solves separately. In the [earlier 109-iteration
  step](../../../z19-gravity-time/candidate/hot/helium/step266/README.md),
  H₂ acceleration reduced the number of gas solves from 34 to 20.
  An outgoing timestep cap acts too late to improve the accepted step.
  [Converged H₂ fields](../../newton/README.md) still require an independent
  check of material energy. A fixed residual cap improved step 106 but
  increased the work at 120.
* The [convection operator](../../../../../src/convection/TDC.jl) in
  the verification checkout may differ from the pinned solver.
  Solver `7dafa1ed` already uses a shared flux in `tdc_F!` with no
  separate squared gradient term to replace. The [nuclear survey](../../nuclear/README.md)
  gives no evidence for adding an isotope solve to address this slowdown.
  Keep the full residual check for any future block correction. The
  Wien-tail guard, matrix reuse thresholds and backward Euler changes
  need their own failure cases and accuracy tests.

## Reproduce

Use the [759-step prefix](../../newton/infrared/cliff/README.md)
in a fresh OUT and the original Run 63 folder Y. These commands
read the checkpoints and write only to OUT.

```bash
set -eo pipefail
p=docs/verification/z19-ion-secant
d="$p/newton/infrared/cliff"
r="$p/timesteps/turns"
a="$OUT/screen"
mkdir "$a"
cp "$OUT/through759/"{solver.csv,h2_stages.csv,prefix.sha256} "$a/"
python3 -B scripts/cloud_step_limits.py "$Y" "$a" 1 759 > "$a/limits.csv"
awk -F, 'NR==1||$5!=$6' "$a/limits.csv" | cmp - "$r/physical.csv"
traces=("$d/angular.csv" "$d/retries/angular.csv")
python3 -B test/check_step_growth.py "$a" --resolve "${traces[@]}" | cmp - "$r/choices.csv"
python3 -B test/check_cloud_reversals.py "$a" "${traces[@]}" | cmp - "$r/summary.csv"
```
