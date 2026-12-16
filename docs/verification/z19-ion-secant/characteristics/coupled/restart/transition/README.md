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

## Refinement and a mixed-row diagnostic

The [first half of the proposal](split/steps.csv) was accepted
at 1,267,690.13 s. Its maximum depths were 0.067215 and 0.080025.
The [second half](split/ir-guard.csv) stopped at face 29 at
0.10245225, again during the endpoint line search. Both experiments
replayed the parent. The extra checkpoint from the half-step trial
is excluded from the reference chain.

For a single [diagnostic proposal](two/step-231/proposal.csv),
retain the pinned momentum equation at each interior face. Let L
be lab power divided by c and P the corresponding ray power
divided by c. Let M denote the first-moment residual and w the
configured streaming weight. The original face residual is

    R = (1 − w) M + w (L − P).

Use the same power divided by c in the adjacent energy rows,

    L − w R = (1 − w) [(1 + w) L − w M] + w² P.

The weight removes the full face residual at unit streaming weight
and leaves the original lab expression unchanged in the diffusion
limit. At intermediate depths this is a row operation with unit
coefficient on the energy equation. It changes the residual away
from convergence and preserves its roots. It keeps the comoving
flux in force work and uses one power with opposite signs on
the shared face. The expanded expression avoids reconstructing a
tiny signal by subtraction from a large background at w = 1.
The original momentum row and the outer characteristic constraint
are unchanged. The probe cannot write checkpoint bundles.

As a control the probe reproduced the reference step 230 clock,
central state, Newton and GMRES counts, time error, depths and
all lab and ray powers. At 231, starting again from the original
230, the full proposed duration converged in 21 Newton and 312
linear iterations. The time error was 1.17826 against 1.2.
The endpoint depth reached 0.10418427. The [effective powers](two/step-231/faces.csv)
differed from pure streaming only on faces 29 and 30. The [sum
of absolute shell corrections](two.csv) to transported energy
was 6.30 × 10³² erg at the endpoint. This accounts for the
mixed-row algebra. It does not reconcile the angular history
with a different transported power.

### Local energy audit

Let D be volume times the scalar minus angular energy density.
For each interval of light-travel length h the change in D
has three contributions up to floating-point errors.

- `residual_erg` is the scalar row residual multiplied by h/c.
- Subtract `div_erg`, the difference in integrated power divergences
  between the energy and characteristic equations.
- Subtract `scatter_erg`, the excess energy from using the previous
  sweep's mean for the elastic-scattering source.

The [per-shell budget](two/step-231/budget.csv) includes the
incoming D. In the summary, `max_fraction` uses absolute D divided
by the total angular energy in that shell. `max_new_fraction`
replaces D by its change during the interval. Both maxima are
taken independently. The first interval ends at the extrapolated
BDF history. The second ends at the proposed endpoint.

### Commands

Prepare the complete original series from the [step 230 archive](../through230/README.md).
The shortened proposal and the mixed diagnostic use fresh Julia
processes. The first command below unpacks profiles. The original
checkpoint bundles and restart records are needed as well.

```bash
export PYTHONPATH=test:scripts
v="$r/through230"
d="$r/transition"
LEG="$OUT/series"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$v/cloud.h5" "$LEG"
cp "$v/history/restart.csv" "$LEG/"
cp -R "$v"/checkpoint-{229,230} "$LEG/"
if "${j[@]}" -L scripts/stream_guard_observer.jl -L scripts/stream_energy_observer.jl \
    -L scripts/stream_split_proposal.jl scripts/cloud_stream_observe.jl \
    "${inputs[@]}" "$LEG" "$OUT/split" 230 232 > "$OUT/split.log" 2>&1; then exit 1; fi
grep -F 'Ray substitution requires pure streaming' "$OUT/split.log"
cmp "$d/split/ir-guard.csv" "$OUT/split/ir-guard.csv"
cmp "$d/split/steps.csv" "$OUT/split/steps.csv"
h5diff -q "$d/split/step-231.h5" "$OUT/split/step-231.h5"
"${j[@]}" test/test_ir_transport_power.jl
"${j[@]}" scripts/stream_mixed_probe.jl "${inputs[@]}" "$LEG" "$OUT/two" 229 230
diff -r "$d/two" "$OUT/two"
python3 -B test/check_stream_transition.py "$LEG" "$d" "$OUT/two" "$OUT/two.csv"
cmp "$d/two.csv" "$OUT/two.csv"
```

## Scattering iteration at fixed starting states

The [two](two.csv), [three](three.csv), [four](four.csv),
[five](five.csv), [six](six.csv) and [eight](eight.csv) pass
experiments start separately at 229 for the step 230 comparison and
at 230 for the step 231 comparison. Each group of trials agrees on
the starting checkpoint digest, proposed duration and both clock
words at the endpoint. Only the number of times the existing
scattering source is updated changes. For each additional sweep,
the previous sweep supplies the source mean at fixed material and
fixed incoming history. The nonlinear solve includes the derivatives
of these additional passes.

The following percentages are the largest **new** scalar versus
angular discrepancy over shells, normalized by the outgoing
state's local angular energy including the bath. They subtract
the discrepancy carried into that interval. Fewer digits are
reported than stored in the per-stage tables.

| Proposal | Interval | Two passes | Three passes | Four passes |
|---|---|---:|---:|---:|
| 230 | First | 15.715% | 5.755% | 0.3432% |
| 230 | Endpoint | 11.391% | 2.047% | 0.0355% |
| 231 | First | 14.621% | 6.775% | 0.4920% |
| 231 | Endpoint | 11.103% | 2.806% | 0.0469% |

| Proposal | Interval | Five passes | Six passes | Eight passes |
|---|---|---:|---:|---:|
| 230 | First | 0.01551% | 0.000706% | 0.00000151% |
| 230 | Endpoint | 0.00154% | 0.0000786% | 0.000000203% |
| 231 | First | 0.02420% | 0.00119% | 0.00000300% |
| 231 | Endpoint | 0.01048% | 0.00901% | 0.00893% |

The accumulated discrepancy is a different quantity. Even with
four passes it reaches 1.387% in shell 37 at the [231 endpoint](four/step-231/budget.csv).
With three passes the peak endpoint difference is actually larger
than with two, because signed differences from the two intervals
partly cancel. Checking only the final state can be misleading.

At [231 with four passes](four/step-231/proposal.csv) the central
temperature changes by −9.35 × 10⁻⁵ K and the H₂ fraction by
+3.05 × 10⁻⁸ relative to the two-pass proposal. These are
comparisons of single proposals. They cannot validate a continued
solution accumulated with two passes. Between six and eight passes the
central temperature at 231 changes by 1.93 × 10⁻⁸ K. Even at eight
passes the largest accumulated discrepancy remains 1.369% in shell 37.

The [eight-pass endpoint ledger](eight/step-231/budget.csv) isolates
another effect. In shell 29 divide each energy term by the local
angular energy including the bath. The mixed transport divergence
contributes 8.92689 × 10⁻⁵, the final scattering update contributes
2.36 × 10⁻⁹ and the nonlinear residual contributes 1.07 × 10⁻¹².
Increasing the scattering work alone cannot reconcile evolution
with different powers. The extra power enters shells 28–30 and
telescopes to zero over the cloud. The local error survives that
global conservation test.

See the [accelerated scattering tests](acceleration/README.md).
The [continuous replay](window/README.md) carries the inherited
difference forward from step 200. No state or intensity is manually corrected.
The [mixed transport experiment](mixed/README.md) tests the pressure
and angular history updates over four steps from step 230.

Use the unpacked series and commands above. Keep the output
directories separate.

```bash
for item in 3:three 4:four 5:five 6:six 8:eight; do
    n=${item%%:*}
    name=${item#*:}
    "${j[@]}" -L scripts/stream_scatter_probe.jl scripts/stream_mixed_probe.jl \
        "$n" "${inputs[@]}" "$LEG" "$OUT/$name" 229 230
    diff -r "$d/$name" "$OUT/$name"
    python3 -B test/check_stream_transition.py "$LEG" "$d" "$OUT/$name" "$OUT/$name.csv"
    cmp "$d/$name.csv" "$OUT/$name.csv"
done
```
