# When can a weak Lyman–Werner field use less solver work?

[Run 93 forward](run93.csv) · [Run 93 net](run93-net.csv) · [Run 94 forward](run94.csv) · [Run 94 net](run94-net.csv) · [Checkpoints and frames](lw-samples.tar.xz)

| Saved endpoints | Largest unshielded forward rate × Δt | Largest absolute net LW rate × Δt / n(H₂) |
| --- | ---: | ---: |
| Run 93 steps 125–147 | 4.28 × 10⁻⁸ | 2.10 × 10⁻¹⁴ |
| Run 94 steps 169–178 | 1.21 × 10⁻⁸ | 8.79 × 10⁻¹⁴ |

These are independent maxima over shells and accepted endpoints.
The two windows sample different phases. The unshielded estimate uses
the checkpoint group energy, the configured frequency width Δν and
the native coefficient 1.38 × 10⁻¹² c / (4π × 10⁻²¹ Δν). It assumes
the shielding factor is unity. The net estimate uses the signed source
from the chemistry calculation, including shielding and the reverse
reaction, before taking its magnitude. Its largest value is in shell
98 of Run 94 at step 169. The denominator uses HDF5 density and
composition. The net numerator uses the same encoded rate as the
explorer. This checks conversion and display, leaving the reaction
model itself to separate tests. Neither estimate integrates the
stage trajectory. Cancellation can mask rapid opposing rates.

## Numerical recommendation

Keep the existing temporal weights. Density already limits the
[measured steps](../README.md). If the LW update alone prevents
a nonlinear solve from finishing, test an inexact intermediate
update during the outer H₂ cooling iteration. The original
[provisional experiment](../../../../../../../lw-predictor/origin/chemistry/span/native/collapse/thermal/README.md)
showed savings earlier in collapse and little gain later. Its loose
weighted update ceiling depended on unverified quadratic convergence.

* Apply only when every other update passes. Keep the coupled residual,
  positivity tests and flux equations. Evaluate in every shell at
  both stages, with the full proposed step duration.
* Use the tighter existing Newton and line coupling budgets as a
  screening scale. Require small unshielded forward exposure, energy
  exchange and energy defect relative to the gas acoustic energy, and
  impulse relative to the sound speed. Check incident radiation and
  the neighboring fluxes. Retain full accuracy whenever the estimate
  fails, a row thermalizes, illumination changes or the estimate is
  unavailable. An accepted stage still needs a fresh, fully converged
  solve.
* Compare cumulative exposure and transported energy to strict runs
  through first light and moving fronts before enabling such a policy.
  A local screen alone cannot protect downstream shells.

In the [Run 92 surface test](../../../../../../exchange/surface/README.md)
a one part per million LW perturbation already changed specific heating
by 1.20 × 10⁻⁶ in units of sound speed squared over step 192, while
shielded forward exposure was only 2.10 × 10⁻¹¹. Using H₂ abundance
alone to choose the tolerance would miss this transition. No solver
or production tolerance was changed for these measurements.

## Repeat

Use Python 3.11+, HDF5 tools and the verification checkout. Use an
empty work directory. The last command also needs Node, Playwright,
Chromium and a viewer serving the corresponding runs.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/pressure-precision/growth/acceleration/stages/history/window/exposure
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/lw-samples.tar.xz" -C "$work"
for tag in run93 run94; do
    if [[ $tag == run93 ]]; then first=125; last=147; else first=169; last=178; fi
    r="$work/lw-samples/$tag"
    python3 -B scripts/lw_budget.py --history "$r" "$r/pin/prefix.sha256" "$first" "$last" | cmp - "$d/$tag.csv"
    python3 -B test/check_cloud_lw_steps.py "$r" "$first" "$last" | cmp - "$d/$tag-net.csv"
done
node test/explorer_cloud_lw.cjs "$VIEWER" "$work/lw-samples"
```

The 390-pixel viewport check covered 3,333 shell samples and all
33 history peaks and shell indices, including CSV export. The maximum
relative discrepancy was 2.24 × 10⁻⁶ rounded up. For these data the
largest allowed discrepancy from rounding the density and elemental
mass fraction logs plus the H₂ fraction is 4.46 × 10⁻⁶ rounded up.
The check verifies the range assumptions before using this bound.
