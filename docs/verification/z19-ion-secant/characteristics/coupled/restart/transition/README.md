# The IR streaming limit after Run 66 step 230

The reference leg requested steps 221 through 240. It finished 230.
Replaying 230 from checkpoint 229 reproduced the accepted profile,
solver record, material state, angular digest and source history.
Replaying the next proposal reproduced the same error in the Newton
line search. No accepted solution exists for step 231 in Run 66.

The [first affected face](ir-guard.csv) is 29. Shell 28 contributes
a full radial optical depth of 0.10091042 and shell 29 contributes
0.10724560. Their arithmetic mean is 0.10407801. These are
stage-state continuum transport opacities multiplied by density and
radial shell width. This quantity determines the radiation momentum
closure. It differs from the molecular line optical depth.

The trial occurred in the endpoint solve at θ = 1. The 742,595.69 s
in the table is the BDF stage duration, C₂ times the proposed
2,535,380.27 s step. The requested interval starts at step 230,
where the maximum pair depths were 0.04513744 and 0.06249574 in
the two stages. The trial values alone cannot establish that an
accepted endpoint would require mixed transport.

The pinned solver uses a quintic interpolation between depths 0.1
and 1. At the observed pair depth the streaming weight is
0.999999076024. Even here the momentum row no longer sets the lab
power equal to the characteristic power. The [direct substitution](../../README.md#subtracting-the-background)
is restricted to exact equality. Its guard remains in the
reference driver.

## Reproduce the guard

Use the [step 220 setup](../through220/README.md#reproduction)
and the original accepted output through 230 as `LEG`. The replay
needs both step profiles and checkpoint bundles. A reconstruction
from the packed profiles is also suitable when the original step
records and bundles are present. The observer records the trial
inputs and propagates the original error.

```bash
o="$OUT/guard231"
if "${j[@]}" -L scripts/stream_guard_observer.jl scripts/cloud_stream_observe.jl \
    "${inputs[@]}" "$LEG" "$o" 230 231 > "$o.log" 2>&1; then exit 1; fi
grep -F 'Ray substitution requires pure streaming' "$o.log"
grep -F '_trial_merit!' "$o.log"
test ! -e "$o/checkpoint-231"
cmp "$o/ir-guard.csv" "$r/transition/ir-guard.csv"
```
