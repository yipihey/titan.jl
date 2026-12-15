# Prospective checks of 5c940226 over steps 231–356

The [continuous prefix](prefix.sha256) extends through the first
29 accepted steps after the wall-budget restart at 327. The same
solver and inputs were retained. Rechecking the prefix ending at
327 against the running data succeeded. The mobile explorer matched
all 22 H₂ solver histories across 331 frames after restart.

## What would change?

On [126 consecutive saved states](limits.csv), the expanded
temperature criterion never tightens a proposal. The compression
bound tightens one, at 276. A [coupled replay](../../newton/secant/surface/compression/README.md)
confirms that this avoids one retry. It does not consistently
improve agreement with finer temporal resolution.

The [growth comparison](bounds.csv) holds the original states
and error histories fixed. It uses the recorded maximum of the
two stage counts. The checkpoint lacks the Cauchy flag, so the
test enumerates values consistent with the observed growth and
reports the range of possible changes to that factor. The screen
requires a following step in the prefix and a clean TR-BDF2
controller decision. It excludes other limiters and repeated
attempts. For full eligibility conditions see [growth_bounds](../../../../../test/check_step_growth.py).

| Predicted change to next proposal | Eligible steps | Original next step retried |
|---|---:|---:|
| Shorter for all compatible flags | 6 | 0 |
| Longer for all compatible flags | 5 | 0 |
| Unchanged for all compatible flags | 78 | 13 |
| Shorter or unchanged | 16 | 2 |
| Total | 105 | 15 |

The two ambiguous changes preceding a retry are 253 and 276.
The four other error rejections, at 282, 295, 324 and 339, lie
outside this growth screen. Convection limited the proposal at
281 and the other three followed a retried step. There were no
Newton rejections in the entire 126-step interval. The comparison
cannot predict the downstream effects of adopting all the changes.
The stage counts include repeated H₂ refreshes. They are a poor
standalone predictor of the specific error retries observed here.

## Reproduction

Use the [Run 63 setup](../../README.md) and a fresh directory.
The original 327 prefix is checked again after resumption.
The [timing table](cost.csv) isolates the first step after restart
because it includes Julia compilation.

```bash
p=docs/verification/z19-ion-secant/timesteps/screen
d="$OUT/through356"
python3 -B scripts/cloud_prefix.py "$Y" 327 "$OUT/through327" --extend
cmp "$OUT/through327/prefix.sha256" "$p/../prefix.sha256"
python3 -B scripts/cloud_prefix.py "$Y" 356 "$d" --extend
cmp "$d/prefix.sha256" "$p/prefix.sha256"
python3 -B scripts/cloud_cost.py "$d" 327 328 356 | cmp - "$p/cost.csv"
python3 -B scripts/cloud_step_limits.py "$Y" "$d" 231 356 > "$d/limits.csv"
cmp "$p/limits.csv" "$d/limits.csv"
python3 -B test/check_step_growth.py "$d" --bounds | cmp - "$p/bounds.csv"
awk -F, 'NR > 1 {
  k = $7 < 0 ? "shorter" : ($6 > 0 ? "longer" : ($6 == 0 && $7 == 0 ? "same" : "ambiguous"))
  n[k]++
  retried[k] += ($8 + $9 > 0)
} END { for (k in n) print k, n[k], retried[k] }' "$p/bounds.csv"
```
