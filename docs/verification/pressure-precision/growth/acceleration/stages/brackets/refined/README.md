# Third time resolution through 10⁹ cm⁻³

The [dense collapse comparison](dense/README.md) extends the same
checks through 10¹⁴ cm⁻³. The finer calculation reaches that density
379.3–379.9 years later.

[Crossings](phase.csv) · [Shell measurements](profiles.csv) · [Checkpoints and frames](pair8.tar.xz)

Repeat the [paired comparison](../README.md) with Run 94 as control and
Run 95 as trial. At 10⁷ cm⁻³ their central temperature pairs span
137–144 and 139–142 K. At 10⁸ cm⁻³ the intervals are 386–404 and
394–402 K. Both overlap, and at the latter crossing the mass-weighted
temperatures inside face 65 also overlap at 491–511 and 493–503 K.
The previous comparison used face 64. Compare integrated quantities
only within each common sphere.

At 10⁸ cm⁻³ the two finer runs still have disjoint sampled central
fractions for hydrogen in H₂ (0.004014–0.004259 and 0.003850–0.003954)
and deuterium in HD (0.004294–0.004590 and 0.004132–0.004259).
The time offset spans −1,806 to +1,708 years. The brackets measure
sampling at first crossing. They cannot settle temporal convergence
of the chemistry or the sign of the time offset.

At [10⁹ cm⁻³](crossing9.csv) the H₂ and HD pairs overlap. The central
temperature samples span 606.72–615.52 K and 616.16–620.15 K.
The mass-weighted temperatures inside face 61 span 684–694 K and
690–695 K. Run 95 reaches this density [156–672 years later](time9.csv).
This additional crossing uses the original runs. The compact archive
ends at 10⁸ cm⁻³. All sixteen states passed the mobile check.

Follow the parent setup for work, VIEWER and PYTHONPATH. All twelve
saved states also passed the mobile comparison and download check.
The largest relative difference in reconstructed density was 2.0 × 10⁻¹⁵.

```bash
set -eo pipefail
d=docs/verification/pressure-precision/growth/acceleration/stages/brackets/refined
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/pair8.tar.xz" -C "$work"
cmp "$work/pair8/phase.csv" "$d/phase.csv"
python3 -B test/check_collapse_brackets.py "$work/pair8" | cmp - "$d/profiles.csv"
python3 -B test/check_collapse_brackets.py --save "$RUN94" "$RUN95" 8 "$work/again" | cmp - "$d/profiles.csv"
node test/explorer_hydrogen_crossings.cjs "$VIEWER" "$d/profiles.csv" run94 run95
python3 -B test/check_collapse_brackets.py --save "$RUN94" "$RUN95" 9 "$work/through9" > "$work/all.csv"
head -13 "$work/all.csv" | cmp - "$d/profiles.csv"
{ head -1 "$work/all.csv"; tail -4 "$work/all.csv"; } | cmp - "$d/crossing9.csv"
{ head -1 "$work/through9/phase.csv"; tail -1 "$work/through9/phase.csv"; } | cmp - "$d/time9.csv"
node test/explorer_hydrogen_crossings.cjs "$VIEWER" "$work/all.csv" run94 run95
```
