# Sensitivity to LW energy in the collapsing cloud

At the 1,000 shell endpoints of steps 221–230, doubling the
Lyman–Werner energy on a copy of the state increased the instantaneous
photodissociation rate by at most [1.066 × 10⁻¹⁵ per H₂ molecule
per timestep](230/peak.csv). The peak was always in shell 97.
At step 230 it was 3.55 × 10⁻¹⁶, compared with 2.50 × 10⁻²³
at the centre. Even setting the shielding factor to one in the
direct rate estimate gives a maximum below 8.70 × 10⁻⁹ over
these ten endpoints. That last estimate holds the energy density
fixed and does not represent transport without shielding.

The [individual samples](230/shells.csv) use the native checkpoint
and residual evaluator. The net LW source can be small because
production and destruction cancel. For the implemented kinetics at
fixed material state, let R(E) be the signed rate of production of
H₂ by the LW channel at group energy density E in erg cm⁻³. The
reverse term is independent of E and the forward rate is linear in
E. Therefore

    dt [R(E) − R(2E)] / n(H₂) = dt C f_sh E

where C is the unshielded coefficient in the solver, f_sh is the
shielding factor and dt is the accepted interval in seconds.
The two sides are recorded as `measured` and `direct`. The check
allows for roundoff in both sampled rates and the analytic product,
as in the [stage response test](../through180/response/README.md).
The column `net` is signed dt R(E) / n(H₂). The explorer reports
its magnitude using stored profile precision.

At step 223 in shell 1, the reverse term offsets 39.78% of the
forward sink. The signed net fraction is −3.89 × 10⁻²⁸ while the
direct sensitivity to doubling E is 6.46 × 10⁻²⁸. Across all 2,000
samples from steps 211–230, the largest relative difference between
the measured and analytic responses is 6.67 × 10⁻¹⁶ or less.
The peak net shell agrees with the [archived explorer audit](../through220/lw/lw-step.csv)
at every step from 211 through 220. Peak and central net magnitudes
differ from the archived values by at most 3.50 × 10⁻⁸ in relative
terms. The [checkpoint digests](checkpoints.csv) specify the inputs
independently of the replay directory name.

## Decision for the solver

During a material prediction, an estimated LW energy error δE
has direct fractional sensitivity h C f_sh |δE| over stage
duration h at fixed material state. Compare it in every shell
with the existing H₂ error allowance in the same units. A small
value supports a cheaper prediction. It cannot certify an accepted
step. Evolving shielding, transport between shells, gas heating
and a source that brightens during the stage require a refreshed
coupled residual and a local radiation check. See the [bright
pulse test](../through210/pulse/README.md) for a case requiring
a second correction.

No abundance floor, switch time, modified tolerance or change to
the reference trajectory was used. These frozen endpoint estimates
do not bound the integrated abundance error. The step 231 trial
encountered the IR streaming limit. It contributed no data.

## Reproduction

Use the [step 220 setup](../through220/README.md#reproduction)
with one thread per numerical library. The [earlier ten
endpoints](220/peak.csv) provide a control using archived checkpoints.
For the next ten, use the accepted checkpoint directory from the
continuation after 220 as `LEG`. Only checkpoint bundles are read.

```bash
d="$r/lw-exposure"
LEG="$r/through230"
"${j[@]}" scripts/stream_lw_exposure.jl "${inputs[@]}" "$r/through220" "$OUT/220" 211 220
"${j[@]}" scripts/stream_lw_exposure.jl "${inputs[@]}" "$LEG" "$OUT/230" 221 230
diff -r "$d/220" "$OUT/220"
diff -r "$d/230" "$OUT/230"
```
