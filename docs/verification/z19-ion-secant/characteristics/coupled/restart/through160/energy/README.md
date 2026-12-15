# Why step 151 passes the H₂ check with a large energy defect

The [control](audit/checked.csv) reproduces the accepted step. Its
signed imbalance after correcting the IR surface power is
−4.75866 × 10³⁹ erg. The [retained gas rows](gas-summary.csv)
place −4.73850 × 10³⁹ erg in the endpoint solve with the H₂ losses
held fixed. The H₂ convergence check measures the **change** in
losses on a fresh sweep. Its small value cannot establish that
the gas equation was solved accurately with the old losses.

Of the signed endpoint gas residual, 93.6% comes from shells 51–60.
To reproduce this fraction, select solve 4 in the [shell table](gas/151/control/gas.csv)
and divide the sum of `row` over that range by its sum over all shells.
The largest absolute contribution is in shell 57. The largest
fraction relative to shell acoustic energy is 5.62 × 10⁻⁵ in shell 2.
This distinction matters because shell masses span many orders of magnitude.

## Accounting

The [observer](observer/line_work.csv) consumes the existing final
stage residuals, without another transfer. It records temperature
and continuum powers in erg s⁻¹. If a temperature equation includes
continuum energy, subtract the corresponding continuum equations
before counting gas work. No shell in either observed step uses
this combined row. The TR integration interval is γ Δt (1 + B)
and the BDF interval is C₂ Δt. The independent gas audit starts
with stage durations which already contain γ or C₂.

The [closure table](closure152.csv) subtracts signed held gas work,
escaped minus held H₂ energy and the signed sum of the six continuum
rows from the signed boundary-corrected imbalance. The leftover is
3.10 × 10⁻¹² of H₂ escape at 151 and 1.13 × 10⁻¹¹ at 152. Its origin
is unresolved. At 152 the H₂ refresh dominates. These two local
tests do not bound the accumulated error of the trajectory.

## Separate one-step solves

Every trial starts at its own original predecessor. The [gas check](../../through120/energy/README.md)
uses the existing H₂ thermal tolerance of 10⁻⁶ on the held gas work
divided by shell mass times sound speed squared. This is an experimental
exit criterion. The combined mode also allows a constrained fit
of the Krylov search direction.

| Step and mode | Accepted duration (s) | GMRES including retries | Absolute imbalance / H₂ escape |
|---|---:|---:|---:|
| 151 control | 5.92890 × 10⁸ | 971 | 6.81 × 10⁻⁵ |
| 151 gas check | 2.96445 × 10⁸ | 3,668 | 1.21 × 10⁻⁷ |
| 151 combined | 5.92890 × 10⁸ | 1,585 | 4.79 × 10⁻⁷ |
| 152 control or gas check | 7.11469 × 10⁸ | 1,074 | 4.79 × 10⁻⁷ |

At 151 the check alone blocked an inaccurate exit. The attempt
ultimately failed and the retry took half the original duration.
The [combined trial](combo-summary.csv) needed one secondary fit
and passed all four [exit checks](audit/exits.csv). At the same
clock as the control the imbalance fell by a factor of 142 at
63% higher GMRES cost. The [matched states](audit/matched.csv)
differed by at most 0.0376 K in temperature and 1.94 × 10⁻⁷ in
relative density. H₂ escape increased by 4.51 parts per million.
The [refinement study](refinement/README.md) matches the held-only
151 result to a direct half step and isolates the recovery search.
At 152 the
check leaves the accepted state unchanged. Retain these as solver
experiments. A smaller energy residual alone cannot establish
temporal accuracy or validate the weak radiation groups.

## Reproduction

Use the [archive setup](../README.md#reproduction). To reproduce
the archived checks, add the native bundles to the unpacked series.
The step 152 trial uses the original 151 state.

```bash
en="$v/energy"
ref="$OUT/read160"
cp -R "$prior/checkpoint-150" "$v"/checkpoint-{151,152} "$ref/"
gas="$en/gas"
combo="$en/combo"
obs="$en/observer"
"${j[@]}" test/check_stream_energy.jl "${inputs[@]}" "$ref" "$OUT/gas-audit" "$gas" "$combo"
diff -r "$en/audit" "$OUT/gas-audit"
python3 -B test/check_stream_gas_work.py "$gas" "$OUT/gas-audit" "$OUT/gas-summary.csv"
python3 -B test/check_stream_gas_work.py "$combo" "$OUT/gas-audit" "$OUT/combo-summary.csv"
python3 -B test/check_stream_closure.py "$ref" "$obs" "$OUT/closure152.csv" "$gas" --export="$OUT/verified.json"
cmp "$en/verified.json" "$OUT/verified.json"
for f in gas-summary combo-summary closure152; do cmp "$en/$f.csv" "$OUT/$f.csv"; done
```

To regenerate, set fresh paths before repeating the audits above.
The observer also needs original 149 and 150 for its parent check.
It verifies step records and stages before advancing.

```bash
gas="$OUT/gas"
combo="$OUT/combo"
obs="$OUT/observer"
"${j[@]}" scripts/cloud_stream_projection.jl --modes=control,held "${inputs[@]}" "$ref" "$gas" 151 152
"${j[@]}" scripts/cloud_stream_projection.jl --modes=combined "${inputs[@]}" "$ref" "$combo" 151
"${j[@]}" -L scripts/stream_energy_observer.jl scripts/cloud_stream_observe.jl \
    "${inputs[@]}" "$OUT/through150" "$obs" 150 152
cmp "$v/leg/parent-stages.csv" "$obs/parent-stages.csv"
head -5 "$v/leg/stages.csv" | cmp - "$obs/stages.csv"
```
