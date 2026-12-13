# Pressure work in four independent coupled advances

Start each solve at its unaltered 341bbab predecessor. The old and
two experimental solvers advance exactly the same duration at each
sample. All eight trials completed TR-BDF2 with spectral H₂ coupling.
The comparison includes the effect of the pressure change on both
stages and the rest of the state. It gives no information on how
errors propagate from one of these steps into the next.

## Central infrared energy

The four energy columns are in erg cm⁻³. The last column is the
time-averaged net outward flux per unit area of the first interior
face for af78d1e, in erg cm⁻² s⁻¹. Negative flux here means net gain.

| Step | Initial | Old endpoint | Donor 2596df8 | Reconstructed af78d1e | Mean loss |
|---:|---:|---:|---:|---:|---:|
| 300 | 6.96655e−8 | 6.19142e−8 | 6.96264516e−8 | 6.96264518e−8 | +6.07125e−6 |
| 340 | 3.65300e−11 | 2.94363e−11 | 3.76316e−11 | 3.76316e−11 | −1.07730e−3 |
| 357 | 2.07765e−13 | 1.06874e−13 | 2.23443e−13 | 2.23443e−13 | −1.07908e−3 |
| 358 | 1.06874e−13 | 3.02215e−29 | 1.25688e−13 | 1.25688e−13 | −1.07909e−3 |

At step 358 the [original](../balance.csv) signed infrared residual
is +5.40609e14 erg. Both [donor](donor/balance.csv) and
[reconstructed](face/balance.csv) trials give −0.46129 erg with the
same incoming energy and 0.012129365862297506 s duration. The raw
controller value changes from 0.84979 to 0.004906 in af78d1e.
The [donor stages](donor/trial.csv) and [reconstructed stages](face/trial.csv)
have all six central energy masks off at return in each case.
Across all 48 group balances the largest magnitude of the integrated
residual divided by duration and face area is 1.59e−16 erg cm⁻² s⁻¹
or less. This checks the central rows only.

At 300 the [frozen endpoint test](../README.md) predicted a negative
instantaneous loss using the revised formula on the old state. The
coupled trial has positive mean and endpoint losses. The difference
illustrates why a fixed-state substitution alone cannot predict the
new evolution.

The two candidate pressures use the same first-cell energy at an
outward face with zero reconstructed slope. At all four steps the
largest difference in group 1 between candidates occurs in shell 2.
It is [5.265e−9](pair-300.csv) erg cm⁻³ at 300, [4.022e−12](pair-340.csv)
at 340, [5.718e−14](pair-357.csv) at 357 and [6.862e−14](pair-358.csv)
at 358. The [smooth refinement](../spatial/README.md) discriminates
their spatial orders. Over these isolated steps, comparing either
candidate to the original gives maximum pointwise relative temperature
and density differences of 5.27e−12 and 4.54e−12 respectively.
The maximum absolute difference in 2 n(H₂) / n_H is 2.35e−14.
These bounds apply only to this experiment. A continuous collapse
and refinement of the coupled solution remain necessary.

## Reproduce

Use [the independent advance procedure](../README.md#independent-single-step-pressure-tests)
for each project, with distinct output directories DONOR and FACE.
Set HERE to this directory. Compare the saved input, duration, final
time and mesh in the stage reduction before comparing the other fields.
The endpoint hashes identify the particular files used here. The
state comparisons use the numeric datasets independently of file metadata.

```sh
set -e
for name in donor face
do
  dir="$DONOR"
  if [ "$name" = face ]; then dir="$FACE"; fi
  cmp "$dir/trial.csv" "$HERE/$name/trial.csv"
  cmp "$dir/balance.csv" "$HERE/$name/balance.csv"
  for k in 300 340 357 358
  do
    python3 -B scripts/compare_cloud_states.py "$TRIAL/ck/ck_000000$k.h5" \
      "$dir/trial_000000$k.h5" > "$dir/fields-$k.csv"
    cmp "$dir/fields-$k.csv" "$HERE/$name/fields-$k.csv"
  done
done
for k in 300 340 357 358
do
  python3 -B scripts/compare_cloud_states.py "$DONOR/trial_000000$k.h5" \
    "$FACE/trial_000000$k.h5" > "$FACE/pair-$k.csv"
  cmp "$FACE/pair-$k.csv" "$HERE/pair-$k.csv"
done
```
