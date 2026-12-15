# Central H₂ destruction in Run 63

Steps here are managed Run 63, using the original secant method.
All measurements are accepted snapshots. The [central rate](chem.csv)
changes sign between steps 225 and 226, while the [volume-integrated
chemical source](integrated.csv) remains positive. The latter sums
reaction rates and excludes advection across the boundary.

| Step | Central T (K) | Central xH₂ | Central net H₂ (cm⁻³ s⁻¹) | Contiguous central loss shells | Maximum diameter depth | Gas solves | Newton |
|---|---:|---:|---:|---:|---:|---:|---:|
| 215 | 1,236 | 0.92455 | +33.0 | 0 | 75.7 | 22 | 78 |
| 225 | 1,505 | 0.99094 | +32.4 | 0 | 313.5 | 20 | 72 |
| 226 | 1,528 | 0.99070 | −107.2 | 40 | 356.1 | 16 | 62 |
| 230 | 1,636 | 0.98171 | −1,993 | 43 | 596.8 | 12 | 35 |

At 230 neutral reactions dominate the central loss. The inner 43
shells extend to 1.077 × 10¹⁴ cm and lose 2.62 × 10⁴⁵ molecules/s.
The net chemical source over all shells is +1.83 × 10⁴⁷ molecules/s.
The local equivalent [neutral binding power](binding.csv) is
−161.8 erg/g/s against a line loss of 146.5 erg/g/s. The energy
of dissociation is already in the equation of state. Adding the
binding power as another source would double count it.

## Reading the solver history

The [stage counts](h2_stages.csv) decline even though the [line
depths](history.csv) keep increasing. From 215 to 230, Newton work
per gas solve falls from 3.55 to 2.92, while the number of gas solves
falls from 22 to 12. The first midpoint thermal defect falls from
0.0255 to 0.0133. Both the response of the gas and the step size change.
The [timestep](solver.csv) drops from 2.38 × 10⁸ to 3.18 × 10⁷ s,
or from 0.167 to 0.142 of the [central free-fall time](acoustics.csv).
Thus fewer Newton iterations per step still correspond to more work
per year of physical evolution. Attribution requires a fixed-state test.

The [controller comparison](bounds.csv) with `5c940226` would
shorten eight proposals and lengthen seven at 215–229. No original
next step retried. Neither [physical limit](limits.csv) activated.
The central log density changes by about 0.23–0.28 in the four
steps listed. The chemical reversal is a sampled sign change.
Refine timesteps and shell masses before assigning a precise onset.

## Reproduction

Use the [parent environment](../README.md) and a fresh OUT. The
optical history on the public explorer was verified at phone size
across 232 frames, comparing 3,234 values in 231 verified snapshots
and a gap at 231. The 22 solver histories also passed. The prefix
digest changes with history length. All previous numerical optical
depth fields through 215 must remain identical.

```bash
p=docs/verification/z19-ion-secant/newton/secant/turnover
d="$OUT/through230"
q="$OUT/rays230"
python3 -B scripts/cloud_prefix.py "$Y" 230 "$d" --extend
cmp "$p/prefix.sha256" "$d/prefix.sha256"
python3 -B scripts/cloud_step_limits.py "$Y" "$d" 215 230 > "$d/limits.csv"
cmp "$d/limits.csv" "$p/limits.csv"
python3 -B test/check_step_growth.py "$d" --bounds | cmp - "$p/bounds.csv"
python3 -B scripts/cloud_acoustics.py "$Y" 215 230 | cmp - "$p/acoustics.csv"
python3 -B scripts/cloud_chemistry.py "$Y" 215 230 | cmp - "$p/chem.csv"
for mode in binding integrated
do
  python3 -B scripts/cloud_chemistry.py "$Y" 215 230 --zone "$mode" | cmp - "$p/$mode.csv"
done
"${j[@]}" scripts/line_depths.jl "$TABLES" "$q" "$Y" 0 230
python3 -B scripts/check_line_depths.py "$TABLES" "$Y" "$d" "$q" --explorer | cmp - "$p/history.csv"
head -217 "$p/history.csv" | cut -d, -f1-15,17- | cmp - <(cut -d, -f1-15,17- "$p/../depth/history.csv")
node test/explorer_depth.cjs "$URL" run63 "$p/history.csv"
```
