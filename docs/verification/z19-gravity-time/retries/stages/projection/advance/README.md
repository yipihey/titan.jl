# One advance at the original proposed timestep

The [offline trial](../../../../../../../scripts/cloud_projection_trial.jl)
covered the 1,766,109,827.543571 seconds from Run 60 step 150 through
step 153. The production solver and inputs stayed unchanged. Every
path starts at step 149 and exactly reproduces step 150 to initialize
the solver workspace. The [timings](summary.csv) exclude that step
and include all rejected attempts after it.

| Path | Accepted steps | Retries | GMRES iterations | H₂ transfers | Seconds |
|---|---:|---:|---:|---:|---:|
| Archived controller replay | 3 | 2 | 6,552 | 23 | 267.05 |
| Projected fallback, original proposal | 1 | 0 | 685 | 5 | 34.26 |
| Prescribed durations, original fallback | 3 | 0 | 3,237 | 15 | 137.36 |
| Prescribed durations, projected fallback enabled | 3 | 0 | 3,237 | 15 | 131.70 |

The single longer step reached exactly the same two-part clock. Just
[one correction](free_project_search.csv) used the new direction.
Solve 7, iteration 4 took the full projected correction in the endpoint
stage. The weighted nonlinear norm decreased from 2.9272e−6 to
3.3469e−7. The solver then finished under its existing acceptance
tests. Each [step record](steps.csv) reports the maximum absolute
difference across shells from the reference at the same time. The
free trial's reference is step 153. The index 151 only counts its
own steps.

The two endpoints differ by at most 0.003784 K, 2.044e−19 g/cm³,
0.537 cm/s, 4.819e−6 in the chemical state and 1.675e−6 in the H₂
level populations. Escaping H₂ energy increased by 0.00512%. The
signed energy imbalance changed from −6.67e36 to −4.19e37 erg.
Sum of absolute imbalances divided by escaping energy increased from
0.0420 to 0.2636 parts per million. The single step's error estimate
is 0.03757, compared with at most 0.00906 on the three accepted
control steps.

Both prescribed-duration paths reproduced the reported fields and
energy integrals exactly. The controller histories differ from the
archive because the rejected attempts were skipped, so whole-state
equality is false. No projected rescue was invoked at these step
sizes. Their timing difference reflects run variability.

The observed 7.8-fold speed ratio applies only to this interval.
Its breakdown includes both avoiding retries and taking a larger
step. The prescribed durations need advance knowledge of the accepted
trajectory. They quantify wasted work and cannot serve as an online
controller. The diagnostic needs further tests on other histories and
finer temporal grids before a production decision. The `bytes` column
is cumulative Julia allocation per call, distinct from peak memory.

## Reproduce

Use the [stage study environment](../../README.md), the verification
scripts from this checkout, the solver at `f9eb08e3` and a new OUT.
In Bash run

```bash
set -eo pipefail
mkdir "$OUT"
d=docs/verification/z19-gravity-time
pin="$OUT/prefix.sha256"
cat "$d"/{startup,continuation,crossing,origin,three-body,retries,formation}/prefix.sha256 > "$pin"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/cloud_projection_trial.jl "$TABLES" "$Z" "$pin" "$OUT/trial" 2.840184e14
python3 -B test/check_cloud_projection_trial.py "$OUT/trial" "$d/formation"
p="$d/retries/stages/projection/advance"
cmp "$p/free_project_search.csv" "$OUT/trial/free_project_search.csv"
diff <(cut -d, -f1-24 "$p/steps.csv") <(cut -d, -f1-24 "$OUT/trial/steps.csv")
```
