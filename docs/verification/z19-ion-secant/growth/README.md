# First changed step and growth limits in Run 63

## Isolating the change

Through step 63 all saved state and metadata groups match Run 60.
At 64 the [clocks](paired.csv) are still identical but some state
values differ. The original solver, with only the chemistry
production exception installed in a separate process, reproduced
Run 63's entire state and metadata at 64. The cold replay required
one additional H₂ transfer to initialize its field. Its [three
mask decisions](events.csv) all concerned He²⁺ in shell 77. Two
occurred during the Newton predictor and one after the Krylov solve.
There were no H₂ secant predictions.

The [largest absolute He²⁺ change](states.csv) at 64 is from
3.00 × 10⁻³³ to 8.41 × 10⁻³¹ of helium. The largest temperature
difference is 2.09 × 10⁻¹¹ K or less. Both runs used eight Newton
and 19 GMRES iterations. The error estimates first differ in the
thirteenth decimal place. The next accepted durations differ by
about 0.91 s out of 3.58 × 10¹² s. Later comparisons need matched
times. The [earlier controlled comparison at 266](../../z19-gravity-time/candidate/hot/helium/step266/README.md)
used the Run 60 state at 265. Run 63 evolves from its own initial
condition.

## Why growth by Newton count alone remains risky

From 73 through 88 there were 353 accepted Newton iterations in
59 gas solves, six error rejections and no Newton rejections.
The [accepted stages](h2_stages.csv) used 5,189 of the 6,658
[total GMRES iterations](cost.csv). Of the remaining 1,469,
all were on the six retried steps. The 26 Newton iterations in
the first stage of 79 were spread over two gas solves. This phase
warrants checking the gas solve separately from the outer H₂
iteration. The accepted stages did not use secant extrapolations
in this interval.

The [growth screen](recorded.csv) now uses recorded Newton counts
in both stages. Without a Cauchy flag it retains all choices
consistent with the original outgoing factor. The same no-retry
selection as in the [Run 60 study](../../z19-gravity-time/candidate/controller/late/README.md)
applies. Bounds below refer only to the controller factor on a
fixed accepted state. The [thermal and density tests](limits.csv)
would impose no additional cap.

| Step | Higher stage count | Original next Δt / Δt | With 5c940226 growth rule | Original next step retried |
|---|---:|---:|---:|---|
| 79 | 26 | 0.7500 | 0.8260 | No |
| 80 | 16 | 0.9004 | 0.9000–0.9004 | Yes |
| 82 | 16 | 1.0000 | 0.9000–0.9375 | No |
| 84 | 23 | 0.7500 | 0.8405 | No |

The proposals after 79 and 84 both increase. After 80, just before
a retry, the reduction would be at most 0.05%. These data do not
support adopting that rule as a general cure for oscillations.
The [step 95 replay](step95/README.md) finds a benefit after a
specific expensive stage and checks the work through a common clock.

## Reproduction

Follow the [startup setup](../README.md) and the [Run 60 checks](../../z19-gravity-time/candidate/controller/late/README.md)
with G at `f9eb08e3` and the same single-threaded Julia environment.
Z is the Run 60 output and Y is Run 63. Store the temporary analysis
files in distinct directories.

```bash
base="$OUT/through664"
a="$OUT/ion-through64"
b="$OUT/ion-through88"
u="$OUT/probe-ion-64"
python3 -B scripts/cloud_prefix.py "$Y" 64 "$a" --extend
python3 -B scripts/cloud_prefix.py "$Y" 88 "$b" --extend
python3 -B scripts/red_reversal.py "$Y" 64 --core --z19 > "$a/core.csv"
python3 -B scripts/red_reversal.py "$Z" 64 --core --z19 > "$base/core.csv"
python3 -B test/check_secant_cloud.py "$Z" "$base" "$Y" "$a" "$a/check" --first-change
"${j[@]}" scripts/cloud_ion_release.jl "$TABLES" "$Z" "$base/prefix.sha256" "$u" 64 probe
for group in /state /meta
do
  h5diff -q "$Y/ck/ck_000000064.h5" "$u/trial-64.h5" "$group" "$group"
done
python3 -B scripts/cloud_cost.py "$b" 64 72 88 > "$b/cost.csv"
python3 -B scripts/cloud_step_limits.py "$Y" "$b" 65 88 > "$b/limits.csv"
python3 -B test/check_step_growth.py "$b" --bounds > "$b/recorded.csv"
```
