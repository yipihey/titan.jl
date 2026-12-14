# Hot core and radiation accounting through step 421

**Diagnostic trajectory only.** The [helium audit](helium/README.md)
found that the solver held central He⁺ fixed from 319 through 516.
Pressure, temperature and candidate stellar milestones need reevaluation.

The [64 additional accepted steps](solver.csv) extend the original
Run 60 trajectory from 357 to 421 by 308,218 seconds. All have a
positive [candidate surface flag](diagnostics.csv). At 421 the central
temperature is 55,056 K, the slow core contains 0.00473 M☉ and the
candidate surface encloses 0.00512 M☉. Reported nuclear power is
zero. The [chemistry limitation](../refinement/README.md) remains
unresolved. These data document a numerical experiment.

The [step costs](cost.csv) total 1,634 wall seconds for 824 accepted
Newton iterations and 3,922 GMRES iterations including retries.
The [line work](work.csv) peaks at four gas solves per accepted
attempt. All seven retries are classified as error rejections.
None is a Newton failure or triggered by the [radiation midpoint
test](radiation_midpoints.csv).

## Energy scales

Over these 64 steps H₂ escape totals 5.871 × 10⁴¹ erg.
Relative to that normalization, the sum of absolute per-step
[held versus escaped differences](lines.csv) is 3.74 × 10⁻⁹.
The sum of absolute [global energy imbalances](conservation.csv)
is 3.38 × 10⁻⁶. The sum of absolute individual [radiation energy
residuals](radiation_budget.csv) is 0.673. This last ratio first
exceeds unity on step 419, reaching 1.366. It remains above unity
at 420 and 421. This comparison of energy scales does not measure
the relative error in H₂ escape.

In a thermally coupled shell Titan assembles the gas plus radiation
energy row with the local exchange cancelled analytically. Each
individual radiation energy row still contains that exchange. Thus
global conservation can coexist with large individual group residuals.

## Which groups contribute?

The [energy rows](groups.csv) use instrumented replays of three full
steps. Each endpoint and each integrated radiation budget match the
archive. All 3,600 radiation energy residuals agree between the last
Newton decision and subsequent snapshot. The following percentages
use magnitudes summed over both stages. In all three samples more than
99.9999% of that sum is in shells using the combined thermal row.
Group 2 covers 0.7551 to 11.2 eV and group 4 covers 13.59 to 24.59 eV.

| Step | Group 2 | Group 4 | Masked rows | Peak TR residual / shell acoustic energy | Peak BDF residual / shell acoustic energy |
|---:|---:|---:|---:|---:|---:|
| 357 | 23.69% | 63.74% | 6.03% | 0.0424% | 0.0164% |
| 419 | 43.96% | 46.43% | < 10⁻⁸% | 0.228% | 0.103% |
| 421 | 47.54% | 41.93% | < 10⁻⁸% | 0.151% | 0.0545% |

The last two columns use the sum of absolute group residuals times
the quadrature duration, divided by shell mass times sound speed
squared. Each stage value is repeated on every group row in the file.
The actual midpoint retry checks only the excess at zero energy for
groups 2 through 6 with other terms fixed. The [verification
script](../../../../../test/check_hot_radiation.py) reconstructs that
test exactly. At 419 the constrained contribution is negligible.

For a local sensitivity test the slope in each non-IR group is
V/h + θ m c κ with stage duration h, volume V, stage mass m and
absorption opacity κ. Freeze transport, opacity, emission and work.
In thermalized shells with nonnegative predicted roots subtract
the residual divided by this slope from the group energy density.
Round the result to Float64. Leave all other entries unchanged,
including the compensated IR group. At 419, shell 9 of group 4 in
the TR stage needs a change of about 19 local Float64 spacings.
The largest group 2 BDF residual, in shell 10, needs about seven.

### Recomputing the response

The [offline calculation](../../../../../scripts/cloud_group_response.jl)
applies this change once to a copy of each stage, then calls Titan's
residual evaluator again. Before the change, all 3,600 radiation rows
match the traced originals exactly. The Python check independently
recomputes the proposed energy density in every cell and checks that
the thermal selection agrees. The percentages below are the remaining
gross residual divided by the original gross residual, including group 1.

| Step | Group energies changed | Linear prediction | Recomputed | Change of material rows / original gross |
|---:|---:|---:|---:|---:|
| 357 | 263 | 13.20% | 20.11% | 5.91 × 10⁻¹⁸ |
| 419 | 263 | 10.09% | 19.58% | 2.25 × 10⁻¹⁵ |
| 421 | 269 | 11.27% | 24.46% | 3.30 × 10⁻¹⁵ |

The material column sums magnitudes of changes in the gas or combined
energy row times quadrature duration. It is recorded once per stage
on the first group row. This diagnostic uses the pre-transfer call
with no external H₂ line source in that row. Both stages retain
the original history and the other state variables, including fluxes.
There is no new transfer solve and the second stage does not inherit
the first stage's perturbation. This isolates the response of the
energy rows. It cannot demonstrate that a coupled timestep improves.
No perturbed state is written to disk. A [separate coupled
trial](paired/README.md) recomputes all rows and checks line closure
before accepting a stage.

The [shock retry study](retries/README.md) extends the controller
survey through 516. At 458 the shell near the accretion shock improves
under timestep refinement while central source balances remain poor.

## Reproduction

Use the [Run 60 environment](../README.md) and fresh output folders.

```bash
set -eo pipefail
p=docs/verification/z19-gravity-time/candidate/hot
d="$OUT/through421"
python3 -B scripts/cloud_prefix.py "$Z" 421 "$d" --extend
tail -64 "$d/prefix.sha256" | cmp - "$p/prefix.sha256"
python3 -B scripts/cloud_line_budget.py "$d" > "$d/lines.csv"
python3 -B scripts/cloud_cost.py "$d" 357 421 | cmp - "$p/cost.csv"
python3 -B scripts/cloud_line_work.py "$d" 358 421 "$d/work"
cmp "$d/work/work.csv" "$p/work.csv"
for f in diagnostics solver conservation h2_stages lines radiation_budget radiation_midpoints
do
  awk -F, 'NR==1 || $1+0>357' "$d/$f.csv" | cmp - "$p/$f.csv"
done
t="$OUT/trace419"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G" \
  scripts/cloud_radiation_trace.jl "$TABLES" "$Z" "$d/prefix.sha256" "$t" 1 419 421 357
for k in 357 419 421
do
  h5diff -q "$Z/ck/ck_000000$k.h5" "$t/$k/bins-1.h5"
done
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G" \
  scripts/cloud_group_response.jl "$TABLES" "$Z" "$d/prefix.sha256" "$t" "$OUT/response" 419 421 357
python3 -B test/check_hot_radiation.py "$t" "$d" "$OUT/response" 357 419 421 | cmp - "$p/groups.csv"
```
