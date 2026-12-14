# Line sampling and velocity histories through Run 57 step 178

The [central gas](central.csv) reaches 1321 K and 4.897e−12 g cm⁻³.
H₂ contains 96.26% of its hydrogen nuclei. The [connected half-molecular
region](extent.csv) encloses 1.449 M☉ of gas. All shells have nonnegative
net chemical H₂ production at this endpoint. The [integrated rate](integrated.csv)
is 1.559e47 molecules per second. The [central binding release](binding.csv)
is 94.53 erg g⁻¹ s⁻¹ and the central line loss is 146.85 erg g⁻¹ s⁻¹.
Neither quantity includes compression.

## Angular and frequency sampling

Recompute each [spectrum](check.csv) from the archived populations and
transition probabilities. The maximum discrepancy in either depth or
spontaneous power, normalized to the largest absolute value in the
corresponding spectrum, is below 1.2e−15 through step 178.

| Step | Peak diameter depth | Lines with depth ≥ 1 | Power change from 100 rays | From 200 rays | Shell change from 100 rays |
|---:|---:|---:|---:|---:|---:|
| 170 | 39.49 | 30 | −0.2903% | −0.0758% | 0.3037% |
| 178 | 125.68 | 49 | −0.3316% | −0.0917% | 0.3448% |

Depth is along a central diameter at systemic velocity. For the
[power comparison](refinement.csv), hold the gas fixed and use 400 rays
and eight frequency samples per minimum velocity width in the fine solve.
Compare against 100 or 200 rays with two samples per width. The last
column sums absolute [shell power changes](profile.csv) and normalizes
by the sum of absolute production powers. Doubling frequency sampling
alone at 100 or 200 rays changes escaping luminosity by less than 5e−11
in relative terms. Both production replays recover the original
populations exactly. This test points to the angular integration as
the larger source of sampling error here. It does not determine
the minimum sampling during later collapse.

At 178 the production transfer returns 2.445e29 erg/s through continuum
absorption and 1.419e36 erg/s escapes. The [stage record](h2_stages.csv)
and [line budget](lines.csv) use the original coupled calculation. No
refined gas profile was fed back into it. [Steps 172–178](solver.csv)
advanced 48.72 yr in 1344 s with 236 sweeps and 26,644 GMRES iterations.
See the corresponding [gas diagnostics](diagnostics.csv),
[energy ledger](conservation.csv) and [radiation budget](radiation_budget.csv).

## Reading the velocity chart

Use `?run=run57&view=wave` to inspect the largest signed shell mean
and its zone. The [checkpoint comparison](velocity.csv) checks all 179
frames through 178. For this blue cloud the peak in the first 15,000 yr
is present at initialization. It is 208.97 m/s on face 82 and 200.27 m/s
in shell 83. At 14,531 yr the corresponding speeds are 201.98 and
193.66 m/s. Averaging adjacent faces preserves the sign of the maximum
at every snapshot in this interval. The [red comparison](../../red/startup/README.md)
starts with inward flow throughout.

## Reproduce

Use the [Run 57 setup](../README.md) with its solver 900a318f, original
tables, a fresh OUT and the explorer URL. Use the verification checkout
for all scripts.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
d=docs/verification/z19-density
f="$d/opaque"
mkdir "$OUT"
p="$OUT/through178"
python3 -B scripts/cloud_prefix.py "$RUN" 178 "$p" --extend
cat "$d"/{startup,continuation,crossing,origin,fallback,thermo,molecular,iteration,opaque}/prefix.sha256 | cmp - "$p/prefix.sha256"
python3 -B scripts/cloud_line_budget.py "$p" > "$p/lines.csv"
for k in solver conservation diagnostics radiation_budget h2_stages lines
do
  awk -F, 'NR==1 || $1+0>171' "$p/$k.csv" | cmp - "$f/$k.csv"
done
python3 -B scripts/cloud_molecular_core.py "$RUN" 172 178 | cmp - "$f/extent.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 172 178 | cmp - "$f/central.csv"
for k in binding integrated
do
  python3 -B scripts/cloud_chemistry.py "$RUN" 172 178 --zone "$k" | cmp - "$f/$k.csv"
done
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER")
"${j[@]}" scripts/line_refinement.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$OUT/lines" 170 178
for k in profile refinement
do
  cmp "$OUT/lines/$k.csv" "$f/$k.csv"
done
"${j[@]}" scripts/line_depths.jl "$TABLES" "$OUT/depth" "$RUN" 0 178
python3 -B scripts/check_line_depths.py "$TABLES" "$RUN" "$p" "$OUT/depth" > "$OUT/check.csv"
head -166 "$OUT/check.csv" | cmp - "$d/molecular/check.csv"
awk -F, 'NR==1 || $1>164' "$OUT/check.csv" | cmp - "$f/check.csv"
python3 -B scripts/cloud_velocity.py "$RUN" 0 178 | cmp - "$f/velocity.csv"
node test/explorer_wave.cjs "${URL}?run=run57&view=wave" "" "$f/velocity.csv" 100 --live
python3 -B scripts/cloud_prefix.py "$RUN" 178 "$p"
```
