# Three-body chemistry and line depths through step 280

The [density maximum](peak.csv) first exceeded 10⁸ hydrogen nuclei
cm⁻³ between steps 270 and 271. The [centre](central.csv) crossed
between 271 and 272. These are the first crossings in the combined
175–280 sample. Shell 44 gave way to shell 43 at step 271. The peak
track selects the first maximum of the exported log density at each
step. The hydrogen density here includes the elemental mass fraction
as in the [independent rate calculation](../README.md). The explorer
quantity logn_c uses total mass density divided by the hydrogen mass.

At 4.331555 Myr the cloud still had no identified protostar.

| Step 280 | Centre | Shell 43 |
|---|---:|---:|
| Temperature (K) | 882.31 | 641.48 |
| H nuclei (cm⁻³) | 2.522e8 | 3.468e8 |
| Fraction of H nuclei in H₂ | 0.004866 | 0.004878 |
| Neutral three-body / net H₂ production | 0.9465 | 0.9728 |
| Alternative forward / signed H⁻ production | 1.109 | 2.713 |
| Δt times absolute net rate / H₂ number density | 0.0447 | 0.1127 |

Over steps 237–280 the sum of six channels differed from net
production by at most 7.97e−8 of the sum of absolute rates. The
neutral channel agreed with the independent forward calculation to
within 5.44e−8 relative. Both tests use the saved Float32 rates.
The last row above gives the largest endpoint chemical change
estimates in this interval. An 11% change in the densest shell
warrants a matched-time refinement here. It measures the source
timescale, not the integration error.

For the [alternative atomic collider fit](../README.md) evaluated
on these same states, the forward rate divided by the H⁻ channel
rose from 0.976 to 1.046 in shell 43 across steps 271–272 and
from 0.992 to 1.051 at the centre across 278–279. The calculation
retains the molecular collider factor and helium term. These are
frozen-state ratios. Titan evolved with the original rate throughout.

The [line audit](depths.csv) covered 231 transitions at each of 44
checkpoints. The maximum absolute optical depth bound for any one
line was 0.02683. The deepest line on a diameter at systemic frequency
changed from 146 at step 278 to 23 at step 279. At step 280 the
(v,J) = (0,5) → (0,3) transition at 9.66491 μm had depth 0.009082.
The bound applies to the saved shell profiles and individual lines.
It does not constrain the combined continuum or overlapping lines.

## Reproduction

Use the [pilot](../../README.md) at 601792e and analysis a953cf1.
LINES must be a new directory. Compare each row's SHA-256 digest
against the corresponding checkpoint in [the record](../../prefix.sha256).
The transition identities are in the generated lines.csv.

```sh
python3 -B test/test_cloud_chemistry.py
python3 -B scripts/cloud_chemistry.py "$RUN" 237 280 > central.csv
python3 -B scripts/cloud_chemistry.py "$RUN" 237 280 --zone peak > peak.csv
julia --startup-file=no --project="$SOLVER" scripts/line_depths.jl "$TABLES" "$LINES" "$RUN" 237 280
```
