# Can the LW predictor recover when the gas responds?

This synthetic initial-value test starts from a copy of
[Run 66 at 170](../../through170/checkpoint-170/sha256).
None of the test states enter the cloud calculation. It tests the
[experimental angular preconditioner](../preconditioner/README.md)
with the partitioned predictor and the original nonlinear tolerances.

## Initial data

Add an isotropic LW energy density with a smooth profile
(729/16) x⁴ (1 − x)² where x is radius divided by the cloud radius.
The profile has unit peak at x = 2/3 and zero slope at both ends.
The [driver](../../../../../../../../scripts/lw_pulse.jl) integrates
over spherical shells. Leave flux, gas, other groups, the controller,
and all previously accepted history unchanged.

Set the peak to 2.875865 × 10⁻¹⁴ erg cm⁻³ so the product of the
unshielded forward rate and the original 610,354,419 s proposal is
0.1 at the continuous maximum. This is a chosen test amplitude.
The [shell averages](audit/pulse.csv) differ from the continuous
peak. Shielding, transport and chemical evolution all affect the
actual change. No source maintains the pulse after initialization.

## Coupled response

At the full proposed duration the [pulse and weak control](audit/response.csv)
differ most in fractional H₂ abundance in shell 99. The fraction
of hydrogen nuclei in molecules falls from 0.0001355834 to
0.0001284630 relative to the control, a 5.25% reduction. Gas
temperature is 0.115 K lower there. Shell 100 shows a 2.72%
reduction. Both branches use the same integration method and clock.

The [first joint check](angular.csv) failed at 1.67 × 10⁻³ against
10⁻⁶. Three full Newton iterations brought the material and
radiation equations within their joint tolerance. An independent
restricted radiation check still required a 1.76 × 10⁻⁶ correction.
After another LW solve the joint check reached 7.50 × 10⁻¹² and
the radiation check passed. For the [shorter pulse](quarter.csv)
the first candidate also failed, at 1.09 × 10⁻⁴. Two full Newton
iterations then sufficed. A successful predictor alone would have
missed the need for coupled corrections in both trials.

## Equal duration, identical initial data

| Work | [Original](reference/steps.csv) | [Accelerated](angular/steps.csv) | [Accelerated with cap](quarter/steps.csv) |
|---|---:|---:|---:|
| Accepted fraction of proposal | ¼ | 1 | ¼ |
| Newton retries | 2 | 0 | 0 |
| Accepted Newton iterations | 60 | 30 | 25 |
| GMRES iterations including retries | 6,347 | 202 | 75 |
| IR calls including retries | 7,461 | 878 | 585 |
| Time error estimate relative to tolerance | 0.001956 | 0.03293 | 0.001956 |

Compare only the first and last columns for solver agreement.
The [original solver](reference/restart.csv) halved twice. The
third trial limits the duration to the same 152,588,605 s from the
outset. Only the original paid for rejected attempts. These counts
cannot be used as a speedup factor.

The [largest absolute difference](audit/matched.csv) in H₂ nuclei
fraction is 1.55 × 10⁻¹². The [largest relative difference](audit/differences.csv)
is 6.59 × 10⁻¹² in shell 48. Shells 99 and 100 agree exactly in
that fraction. The maximum temperature difference is 1.57 × 10⁻⁶ K
and the relative difference in integrated H₂ line escape is
−3.06 × 10⁻¹⁰. All three endpoints satisfy the necessary flux
bound at each of [65 thin faces](audit/band.csv).

This tests one pulse on a cold cloud. It leaves open time
convergence at the longer duration, sustained irradiation,
and transfer through an emerging stellar ionization front.
The [nine-step weak-field timings](../preconditioner/interval/README.md)
measure performance separately.

## Reproduction

Use the [parent setup](../README.md#reproduction) for the pinned
solver, inputs and environment. Use a new output directory. Recheck
the archived data with these commands.

```bash
export PYTHONPATH=test:scripts
d="$v/pulse"
weak="$v/preconditioner/trial"
for mode in angular quarter; do
    python3 -B test/check_lw_pulse.py "$Y/config.toml" "$d/$mode" "$OUT/$mode.csv"
    cmp "$d/$mode.csv" "$OUT/$mode.csv"
done
"${j[@]}" test/check_lw_pulse.jl "${inputs[@]}" "$prior" "$OUT/pulse-audit" \
    "$d/reference" "$d/angular" "$weak" "$d/quarter"
diff -r "$d/audit" "$OUT/pulse-audit"
```

To repeat the three integrations, first extract the original pulse
driver. The later version adds an explicit cap to the proposed
duration and records that choice in the experiment contract. The
initial field always uses the unmodified cloud proposal.

```bash
git show f0d283f1:scripts/lw_pulse.jl > "$OUT/lw_pulse.jl"
"${j[@]}" -L "$OUT/lw_pulse.jl" scripts/cloud_ir_coupled.jl \
    --ray-rows --checkpoints=171 --resume="$prior/checkpoint-170" \
    "${inputs[@]}" "$OUT/reference" 128
"${j[@]}" -L "$OUT/lw_pulse.jl" -L scripts/lw_angular_preconditioner.jl \
    scripts/cloud_lw_partition.jl "${inputs[@]}" "$prior" "$OUT/angular" 171
"${j[@]}" -L scripts/lw_pulse.jl -L scripts/lw_angular_preconditioner.jl \
    scripts/cloud_lw_partition.jl --parts=4 "${inputs[@]}" "$prior" "$OUT/quarter" 171
for mode in reference angular quarter; do
    cmp "$d/$mode/steps.csv" "$OUT/$mode/steps.csv"
done
```

Repeat the checks on the new folders with fresh audit output paths.
Checkpoint bytes and timing can differ. The Julia verifier compares
decoded inputs, recomputes the perturbation with higher precision,
replays the angular histories and checks the two words of each
clock. The Python verifier checks each restricted update, the
recorded linear residuals, the full nonlinear acceptance decisions,
and each post-solve radiation check. The [weak control](../preconditioner/trial)
is the existing cloud trial without the pulse.
