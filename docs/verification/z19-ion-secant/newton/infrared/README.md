# Why Run 63 rejected step 595 after Newton convergence

The [follow-up power bounds](faces/README.md) show that the
accepted step also has inconsistent infrared transport in
shell 28. This persists under eightfold timestep refinement.

The recorded `newton_retry` is a stage rejection. The first BDF
endpoint failed the infrared positivity check. **Keep this rejection.**
A repeat with a fresh matrix produced the same failure. The experiment
below drops that repeat only. It leaves the input, rates, error
tolerance, line convergence and angular admissibility tests intact.

## Failure in shell 28

On the proposed 218,677.617 s step all [material solves](control/solves.csv)
converged. At the end of the first BDF solve the two [H₂ closure
errors](control/closure.csv) were 4.92 × 10⁻⁸ and 2.30 × 10⁻⁹
against 10⁻⁶. All linear solves reached their requested targets.
The largest weighted [Newton residual](control/exits.csv) on
that endpoint was 4.02 × 10⁻⁸ in row 6, the infrared energy in
shell 28. Its trial scalar energy was only 3.73 × 10⁻¹⁷ erg cm⁻³.

The [angular trace](guard/infrared.csv) measures the minimum
corrected shell mean on success or the first failed test on
rejection. All three values below are in erg cm⁻³.

| Shell 28, solve 8 | Value |
|---|---:|
| Mean from the angular sweep | 0.1601070980 |
| Streaming correction | −0.1611272573 |
| Corrected mean | −0.0010201593 |

In `TimeRays.split_streaming!` the correction is the outer minus
inner difference of (ray power − lab power) / c, divided by shell
volume and by extinction plus inverse transport length. It accounts
for the change in flux divergence when using the coupled solution.
Here the correction would exhaust the available energy. The code
rejects before rescaling the rays. A small weighted residual alone
cannot certify positive radiation. The failed state was never saved
as an accepted solution.

## A useful part of 5c940226

The [recovery test](recovery/README.md) also forces rejection
after a later H₂ refresh at 594. The guard keeps that necessary
fallback and exactly reproduces unconditional recovery.

The current solver retries a failed endpoint with a fresh
preconditioner whenever sharing was allowed. The proposed commit
checks whether a correction actually used the previous stage's
matrix. For the H₂ solver, a flag reset on every Newton call can
lose that information. Only the first gas solve is eligible, and
later line refreshes call Newton again.

Both successful endpoints illustrate the issue. In [solves 3 and
13](control/trials.csv) the first shared direction passed the
half-merit test. The subsequent gas solves 4 and 14 began with a
fresh matrix. Looking only at the last call would miss both shared
updates. In solve 7 the first line search uses a fresh direction.
Neither successful endpoint tests recovery from a later failure.

The [offline trial](../../../../../scripts/cloud_endpoint_trial.jl)
records the decision across the entire endpoint. Retain a fresh
fallback if a shared correction was accepted, a species was lifted
off its floor during shared reuse, or the saved choice of combined
energy rows differed from a fresh one. [None occurred](guard/fallback.csv).
This test uses one thread and changes methods only in a separate
Julia process.

| [Work at 595](stages.csv) | GMRES | New H₂ transfers |
|---|---:|---:|
| First midpoint | 47 | 2 |
| First BDF endpoint | 84 | 3 |
| Repeated endpoint | 75 | 3 |
| Accepted half step, both stages | 92 | 6 |
| Total, original | 298 | 14 |
| Total, guarded | 223 | 11 |

The first endpoint discarded a nine-iteration linear solve with the
shared matrix before updating the state. After excluding this call,
the entire endpoint repeats in the [control trace](control/linear.csv).
The [comparison](../../../../../test/check_endpoint_trial.py) checks
all retained entries across eight tables allowing elapsed time,
renumbering and work offsets. The [control](control/replay.log) and
[trial](guard/replay.log) each reproduced the complete saved Julia
state at both 594 and 595, including the controller and two-part
clock. Logs give cumulative counts from a cold restart at 593.
A cold transfer replaces one reuse on 594.

This saved 25.2% of GMRES work and three transfers at 595. It did
not change the accepted 109,338.808 s step or prevent the halving.
No wall time improvement is inferred. Before production use, test
positive cases where the fallback must be kept, including failures
after later line refreshes and any dependence on saved scaling or
caches. Keep the other [controller decisions](../../timesteps/README.md)
separate from this optimization.

## What the controller could see

In [steps 584–616](solver.csv) there were five time error rejections,
then 11 recorded as Newton rejections. Neither the wider temperature
window nor the additional compression cap in `5c940226` would have
shortened any of the [33 incoming proposals](limits.csv). Of the
[18 decisions with usable growth bounds](bounds.csv), none would
definitely shrink. In particular, step 594 took six Newton iterations
in each stage with no Cauchy correction, so both versions allow the
requested factor of 0.9022566. The bounds file alone allows two
branches because the standard histories omit the Cauchy count.

The [advance rate](cost.csv) fell from 6,979 simulated seconds per wall
second in steps 584–594 to 501 in 595–599 and 84 in 600–616.
The controller halved the step on five successive attempts at
595–599. The detailed failure diagnosis above is for **595 only**.

## What survived acceptance

We integrated both words of each stored angular intensity with
independent spherical volume weights. In [24 accepted states](ir.csv)
from 593 to 616 every direction is positive. Shell 28's angular mean
and stored scalar energy agree to within 4 × 10⁻¹³ relative.
All 168 sampled values of log energy (shells 27–29), log |F|/c
and log |F|/(c max adjacent E) on both faces of shell 28 match
the binary explorer at Float32 precision.

At step 598 the IR energies in those shells are 0.532, 0.000203
and 0.0645 erg cm⁻³, approximately. The outer face flux divided
by c times the middle energy is 261. The face and zone centre
are different locations. Using the larger adjacent energy gives
0.823. Neither ratio proves local realizability.

With Float32 log extinction and checkpoint density and width,
the paired face depths are approximately 75.4 and 0.229.
The inner face uses the moment equation and the outer one blends
it with ray transport (transition from 0.1 to 1). This is a useful
place to refine in space and time and check the face power balance.
Agreement of the saved means checks bookkeeping only. It cannot
establish the physical accuracy of a deep minimum between bright
neighbours.

## Reproduction

Use the [Run 63 environment](../../README.md), S at `7dafa1ed`
and the [prefix through 583](../../nuclear/README.md).
Use fresh output paths. Each trace starts in its own process.
The observations include compilation. Compare counts and states,
excluding elapsed seconds in the trace files.

```bash
set -eo pipefail
p=docs/verification/z19-ion-secant/newton/infrared
d="$OUT/through595"
b="$OUT/through616"
tr="$OUT/trace595"
o="$OUT/guard595"
python3 -B scripts/cloud_prefix.py "$Y" 595 "$d" --extend
cat "$OUT/through583/prefix.sha256" "$p/extension.sha256" | cmp - "$d/prefix.sha256"
python3 -B scripts/cloud_prefix.py "$Y" 616 "$b" --extend
cat "$d/prefix.sha256" "$p/through616.sha256" | cmp - "$b/prefix.sha256"
awk -F, 'NR==1||$1>=584' "$b/solver.csv" | cmp - "$p/solver.csv"
python3 -B scripts/cloud_cost.py "$b" 583 594 599 616 | cmp - "$p/cost.csv"
python3 -B scripts/cloud_step_limits.py "$Y" "$b" 583 616 > "$b/limits.csv"
cmp "$b/limits.csv" "$p/limits.csv"
python3 -B test/check_step_growth.py "$b" --bounds | cmp - "$p/bounds.csv"
python3 -B test/check_ir_transition.py "$Y" "$b" 593 616 28 | cmp - "$p/ir.csv"
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S")
"${j[@]}" scripts/cloud_retry_trace.jl --exits \
  "$TABLES" "$Y" "$d/prefix.sha256" "$tr" 2.840184e14 594
"${j[@]}" scripts/cloud_retry_trace.jl --endpoint-trial \
  "$TABLES" "$Y" "$d/prefix.sha256" "$o" 2.840184e14 594
python3 -B test/check_endpoint_trial.py "$Y" "$d" "$tr/594" "$o/594" 594 | cmp - "$p/stages.csv"
```

The last check can also run on the archived logs using
`"$p/control" "$p/guard"` in place of the two trace directories.
The normal material failure audit deliberately rejects this case.
