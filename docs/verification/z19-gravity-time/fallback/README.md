# Run 60 through its first backward Euler fallback

After two rejected Newton attempts, [step 174](solver.csv) used a
single backward Euler endpoint. Its reported zero estimate is a
placeholder. Steps 175–177 continued with backward Euler and error
estimates. The [cost](cost.csv) was 152.0 seconds for step 174,
including rejected work, followed by 47.5 seconds for the next three.
The [line budget](lines.csv) independently checks the endpoint
weight against the saved H₂ stage powers.
The [exact replay](attempts/README.md) separates the three failed
midpoint solves from the two recorded timestep halvings.

There were no outward moving faces away from the origin at steps
168–177. The [central temperature](core.csv) stayed within 1.04e−8 K
of its neighbor. At step 177 the centre reached 731.51 K and
1.770e−14 g/cm³, with [12.49%](central.csv) of H nuclei in H₂.
The [neutral three-body binding power](binding.csv) reached 85.39%
of the line loss at the centre and 23.83% over the cloud.

## Accounting for step 175

The [imbalance](balance.csv) is −1.2796641e39 erg, or −0.01191% of
the H₂ energy that escaped that step. The reconstructed gas residual
is −1.2796652e39 erg. The difference between the H₂ power held during
the solve and the refreshed transfer integrates to +8.05e28 erg.
The sum of absolute continuum residuals is 6.20e32 erg. Thus almost
all of this imbalance comes from the gas equation. At steps 174, 176
and 177 the largest term is instead the H₂ exchange difference.

The [reconstruction](parts.csv) evaluates the final state against
the previous conserved state on the same fixed grid. First sum the
gas residuals without held H₂ terms, undoing any thermalized row
combination. Add back the recorded signed integral of held losses.
Report the difference between escaping and held line energy separately.
The momentum contribution uses endpoint velocities. For the binding
energy Q the difference between its increment and the endpoint
linearization is −Q(Δm). The gas row already includes this quadratic
term. Subtract it from the gravity discrepancy to count it once.
The signed remainder is at most 3.31e32 erg on these four steps.
All energy contributions are in erg.

## Locate the discrepancy

A second transfer reproduced the checkpoint level populations and
the archived escaping power exactly at all four endpoints. Per-shell
held terms are unavailable. Use the refreshed shell luminosity
differences to locate the largest absolute gas residual. Bound the
effect of that substitution by multiplying the archived relative
line change by the sum of absolute refreshed shell powers and the
step duration. This bound excludes numerical roundoff.

At step 175 the largest absolute discrepancy is −2.3022e38 erg in
shell 56, with outer radius 3.0984e15 cm, temperature 754.18 K and
mass 7.9139e32 g. The entire absolute change from refreshing line
transfer is 1.648e30 erg. In units of shell mass times sound speed
squared, the maximum is 1.575e−5 in shell 21, with at most 7.07e−12
change from the line refresh. The other three steps have refresh
changes comparable to their largest scaled discrepancies.

The solver normalizes the final residual using a Jacobian row scale
and equation weights. Its ordinary small-step branch allows a
weighted residual up to ten times the Newton tolerance. The acoustic
normalization above measures a different quantity. Identifying the
actual exit branch requires a nonlinear iteration trace. No tolerance
or checkpoint has been changed.

## Reproduce

Use the [Run 60 environment](../README.md). Set SOLVER to the
`f9eb08e3` checkout, Z to the run and OUT to a new directory.
Start at the verification checkout and use Bash with h5dump.

```bash
set -eo pipefail
mkdir "$OUT"
d=docs/verification/z19-gravity-time
p="$d/fallback"
dir="$OUT/through177"
python3 -B scripts/cloud_prefix.py "$Z" 177 "$dir" --extend
cat "$d"/{startup,continuation,crossing,origin,three-body,retries,formation,line-depth,fallback}/prefix.sha256 | cmp - "$dir/prefix.sha256"
python3 -B scripts/cloud_cost.py "$dir" 167 173 174 177 | cmp - "$p/cost.csv"
python3 -B scripts/cloud_line_budget.py "$dir" > "$dir/lines.csv"
python3 -B scripts/cloud_chemistry.py "$Z" 168 177 | cmp - "$p/central.csv"
python3 -B scripts/cloud_chemistry.py "$Z" 168 177 --zone binding | cmp - "$p/binding.csv"
python3 -B scripts/red_reversal.py "$Z" 177 --core --z19 --report-origin > "$dir/core.csv"
python3 -B scripts/cloud_acoustics.py "$Z" 168 177 | cmp - "$p/acoustics.csv"
for k in solver diagnostics h2_stages conservation radiation_budget radiation_midpoints core lines
do
  awk -F, 'NR==1 || $1+0>167' "$dir/$k.csv" | cmp - "$p/$k.csv"
done
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_CPU_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/cloud_be_ledger.jl "$TABLES" "$Z" "$dir" "$OUT/parts.csv" 174 177
cmp "$OUT/parts.csv" "$p/parts.csv"
python3 -B scripts/cloud_be_balance.py "$OUT/parts.csv" "$dir" | cmp - "$p/balance.csv"
```
