# Two ways to recover the proposal at step 161

At the [original checkpoint 160](../checkpoint-160/sha256) the next
proposal was 1.020879573106399 × 10⁹ s. The reference Newton solve
needed a retry. Of 4,183 GMRES iterations charged to step 161, only
767 and 803 are in its accepted TR and BDF stages. A further 1,736
iterations at 162 brought the reference to exactly the proposed
endpoint. Compare both clock words with each independent trial.

| [Matched interval](audit/checked.csv) | Run 66 | [Search](check-search/checked.csv) | [LW estimate](audit/checked.csv) |
|---|---:|---:|---:|
| Accepted steps | 2 | 1 | 1 |
| Newton iterations on accepted attempts | 103 | 63 | 59 |
| GMRES including retries | 5,919 | 2,089 | 1,804 |
| H₂ transfers | 26 | 10 | 10 |
| Absolute energy defects / H₂ escape | 3.34 × 10⁻¹⁰ | 4.61 × 10⁻¹⁰ | 4.64 × 10⁻¹⁰ |
| Largest thin-face flux defect / (c × peak LW energy density) | 3.93 × 10⁻⁸ | 1.45 × 10⁻⁷ | 9.64 × 10⁻¹¹ |

* The [search trial](search/161/free_combined/search.csv) permits the
  projected Krylov direction and checks gas closure at exit. It used
  the first projected fit once. All [eight gas checks](check-search/exits.csv)
  passed without additional iterations. The [flux defect](check-search/band.csv)
  grew despite the reduction in work.
* The [LW trial](endpoint/material.csv) supplies a restricted angular
  starting estimate at the BDF stage and checks the joint equations
  again after correcting LW. Its [eight checks](updates.csv) all
  succeeded. The [local defect](audit/band.csv) is much smaller.
  These GMRES counts omit the cost of the restricted corrections.
  The measured residual is a diagnostic of the discrete equations.
  It does not give the flux error relative to an exact solution.

The [LW result](audit/matched.csv) differs from the two-step
reference by 0.00537 K at most and by 1.85 × 10⁻⁵ in relative
density. Integrated H₂ escape is 5.56 × 10⁻⁵ higher in relative terms.
Between the two single-step results the largest temperature difference
is only 8.97 × 10⁻¹¹ K. Yet LW energy differs by 1.15 × 10⁻²⁴ erg cm⁻³
in shell 4, or 0.351% of the search trial's peak. Neither trial
supplies a state to the reference calculation.

The [weak-band study](weak/README.md) measures what these
corrections would mean for direct H₂ loss at fixed material state.

## Verification

Use the [parent environment](../README.md#reproduction). The archived
input contains the step records through 162 and both new bundles.
The launcher reconstructs the same source history from checkpoint 160.

```bash
p="$v/retry"
out="$OUT/retry161"
ref="$out/input"
mkdir -p "$ref"
cp -R "$v/checkpoint-160" "$p"/checkpoint-{161,162} "$p"/step-16{1,2}.h5 "$p"/{steps,restart}.csv "$ref/"
python3 -B test/check_lw_endpoint.py - "$p/endpoint" "$out/updates.csv"
cmp "$out/updates.csv" "$p/updates.csv"
"${j[@]}" test/check_stream_window.jl "${inputs[@]}" "$ref" "$p/endpoint" "$out/audit" endpoint 162
diff -r "$p/audit" "$out/audit"
"${j[@]}" test/check_stream_energy.jl "${inputs[@]}" "$ref" "$out/check-search" "$p/search"
diff -r "$p/check-search" "$out/check-search"
python3 -B test/check_stream_gas_work.py "$p/search" "$out/check-search" "$out/work.csv"
cmp "$p/workfree161.csv" "$out/work.csv"
PYTHONPATH=test:scripts python3 -B - "$p" <<'PY'
from pathlib import Path
import sys
from check_stream_lw_stage import native
from check_lw_convergence import comparison
p = Path(sys.argv[1])
a,t,x = native(p/"endpoint",161)
b,u,y = native(p/"search/161/free_combined",161)
assert a==b and t==u and x["r"]==y["r"]
for row in comparison([x,y]):
    print(row["field"],row["index"],row["max_abs"],row["over_fine_peak"])
PY
```

To regenerate, use the following commands. Repeat the checks with the
new directories in place of the saved trial folders.

```bash
"${j[@]}" scripts/cloud_lw_endpoint.jl "${inputs[@]}" "$ref" "$out/endpoint" 161
"${j[@]}" scripts/cloud_stream_projection.jl --modes=free_combined "${inputs[@]}" "$ref" "$out/search" 161
```
