# Density controls the trial clock through 246

A cold restart at [237](../through240/leg/checkpoint-237/sha256)
reproduced the decoded material, profiles, angular history,
controller and solver work at [238](equality-238.csv),
[239](equality-239.csv) and [240](equality-240.csv). At 238 the
warm process reused one H₂ transfer. Both made 16 requests.
Container digests differ. Exclude the first step from timing
comparisons because the cold process was briefly paused.

The six new [accepted steps](leg/steps.csv) span 21.20 days.
The [central state](checked/states.csv) reaches 3473 K and
5.15 × 10⁻⁶ g cm⁻³ at 246. The fraction of hydrogen nuclei in
H₂ falls to 0.6914. The experimental branch retains the
[limitations of the parent](../README.md), including unresolved
radiation errors. It is separate from the public reference run.

## Which errors cost time?

Density sets the largest [weighted error](checked/errors.csv)
on all 12 proposals from 238 through 246. At 238, 241 and 244 it
exceeds the acceptance limit of 1.2 in shells 16, 14 and 13
respectively. The largest LW contribution is 3.13 × 10⁻¹⁶
or less. Further relaxing this term would recover zero retries.

The [peak LW energy density](checked/lw.csv) rises from
1.52 × 10⁻¹⁷ at 240 to 5.12 × 10⁻¹³ erg cm⁻³ at 246.
At 246 the direct fractional H₂ destruction over one step,
evaluated at the final material state, is 2.47 × 10⁻¹⁷ in
shell 97 and 1.04 × 10⁻¹⁹ at the centre. Substituting the
previous field changes that estimate by at most 8.42 × 10⁻²⁰
in any shell. This test isolates a local forward rate. It cannot
bound the cumulative effect of freezing the band or predict when
a future UV source will affect the collapse.

## Increasing continuum depth

The [largest pair depth](checked/intervals.csv) rises from
12.45 to 268.39 in six steps. The first-stage scalar residual
normalized by local final angular energy grows from 5.09 × 10⁻⁶
to 3.44 × 10⁻⁴. The inherited scalar and angular energies still
disagree by about 1%. The normalization differs from the
controller error above. Check the [shell terms](checked/mixed.csv.xz)
and the energy exchanged with the gas before interpreting this
branch as a physical solution.

## Origin of the large local residual

The [stage decomposition](stiff.csv) uses the shell with the
largest absolute residual among those with a mixed correction.
For fixed face powers let F be the extra energy convergence per
volume integrated over the stage, and τ the true absorption
coefficient per length times the light travel distance. This τ
can far exceed the optical depth across a pair of shells.
The constant-source increment has endpoint w F and mean v F,
where w = (1 − exp(−τ))/τ and w + τ v = 1.

Subtract those increments from the recorded ones. Divide by
the final angular energy density including the incident bath.
The scalar row then consists of the new storage discrepancy,
the scattering defect, the error in the endpoint shift and
τ times the error in the mean correction. The table retains
the unassigned remainder and both signed and absolute row
energies. Its mean error column uses the local mean as the
denominator, as in the original interval audit.

At 246 stage one, shell 3 has τ = 2.634 × 10⁷. The absorption
term contributes 3.43884 × 10⁻⁴ against a row of 3.43876 × 10⁻⁴.
The remainder is −7.12 × 10⁻⁹. Holding everything else fixed,
the endpoint correction inferred from the row is −w times the
residual, or −1.31 × 10⁻¹¹ in this shell. No correction is applied.
Summing absolute mixed row energies over shells and both stages
gives 8.34 × 10³⁰ erg, 2.15 × 10⁻¹¹ of the escaped H₂ line energy
in the step. This ratio measures the scale of one set of residuals.
It does not test gas energy conservation or bound local errors in
the time dependence of the intensity.

## Reproduction

Use the [parent environment](../README.md#reproduction) and
a new output directory. The Julia trial command repeats the run.
The remaining commands verify the saved copies.

```bash
v="$p/through240"
q="$p/through246"
"${j[@]}" -L scripts/stream_error_observer.jl scripts/ir_mixed_trial.jl \
    "${inputs[@]}" "$v/leg/checkpoint-237" 246 "$OUT/trial246"
for n in 238 239 240
do
    python3 -B test/check_ir_restart.py "$v/leg" "$q/leg" "$n" "$OUT/equality-$n.csv"
    cmp "$q/equality-$n.csv" "$OUT/equality-$n.csv"
done
python3 -B scripts/stream_series.py "$p/leg" "$v/leg" "$p/leg/checkpoint-234" 237 "$OUT/to237"
python3 -B scripts/stream_series.py "$OUT/to237" "$q/leg" "$v/leg/checkpoint-237" 246 "$OUT/to246"
python3 -B test/check_ir_mixed_trial.py "$LEG" "$OUT/to246" 230 246 "$OUT/verify246"
python3 -B test/check_mixed_lw.py "$OUT/to246" "$OUT/verify246/lw.csv"
python3 -B test/check_ir_restart.py --errors "$q/leg" 246 "$OUT/verify246/errors.csv"
"${j[@]}" test/check_ir_mixed_history.jl "$LEG" "$OUT/to246" 230 246 "$OUT/verify246/history.csv"
python3 -B test/verification_csv.py "$q/checked" "$OUT/verify246"
python3 -B test/check_ir_stiff_exchange.py "$OUT/to246" "$OUT/verify246" "$OUT/stiff.csv"
cmp "$q/stiff.csv" "$OUT/stiff.csv"
```
