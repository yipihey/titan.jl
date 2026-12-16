# Radiation time centering during the slowdown of infall

These tests use the [diagnostic mixed branch](../README.md) only.
The high-temperature shielding extrapolation, missing direct LW
exchange and limited spatial resolution remain. The public Run 67
still ends at 260. No production method or tolerance has changed.

## Central velocity

Start from the saved state at 274. Rerun the six adaptive steps
through 280, then divide each accepted duration into two and four
equal parts. The full run reproduces the [original checkpoint
contents](check-x1/restart-280.csv), stage estimates and work at
each step. The angular checks rebuild [870,908](check-x1/history.csv),
[918,590](check-x2/history.csv) and [985,932](check-x4/history.csv)
pieces respectively at the last clock. The two clock words agree at
every comparison. All runs use the same fixed grid.

The [first interior face](refinement/central.csv) is still moving
inward. Its speed peaks near the clock of 276–277. For the interval
ending at 277 the average velocity rate in cm s⁻² is −0.00824,
+0.01539 and +0.02137 at the three resolutions. The coarse step
gets the sign wrong relative to both finer runs. The
[quarter steps](check-x4/collapse.csv) first show a positive secant
over the last quarter of the interval ending at 276. These secants
measure the net change over an interval. The [instantaneous
derivative](../support/summary.csv) at a saved endpoint can differ.
The turnover time remains uncertain.

| At the clock of 280 | Full | Half | Quarter |
|---|---:|---:|---:|
| Central density (g cm⁻³) | 0.0431760 | 0.0432250 | 0.0432375 |
| Central temperature (K) | 37496.24 | 37501.84 | 37503.20 |
| First interior velocity (cm s⁻¹) | −18762.49 | −18736.89 | −18731.97 |
| Mean velocity rate over the final interval (cm s⁻²) | 0.12255 | 0.12067 | 0.12032 |
| Temperature in shell 14 (K) | 10022.68 | 10008.93 | 10005.51 |
| Fraction of H nuclei in H₂ in shell 14 | 0.135580 | 0.136210 | 0.136367 |
| Group 5 in shell 14 (erg cm⁻³) | 1.30736 × 10⁻⁷ | 1.25531 × 10⁻⁷ | 1.24269 × 10⁻⁷ |

The [final profile comparisons](refinement/order.csv) give observed
orders of 1.98 for density and 2.01 for H₂. The velocity maximum
difference moves from face 17 to 16 and has order 1.63. The
[clock comparison at matched density](refinement/fine-phase.csv)
puts the half and quarter runs about 11 s apart there. These are
local time refinement results. They cannot establish spatial
convergence or identify a stellar surface.

The [warmed work comparison](refinement/timing.csv) skips the first
coarse interval in all runs. Advancing 17,406.37 s takes 184, 222
and 415 s on one core per process. The original has three retries,
the refinements none. Simultaneous jobs share machine resources.
Peak process RSS including compilation ranges from 6.82 to 7.34 GB.
For comparison, the full run allocates 5.84 GB cumulatively during
the warmed interval. Output instrumentation is included.

## Why the original proposal fails

Let P(T) be the integral of the Planck energy density over one
group. In the first stage Titan evaluates material properties at
the arithmetic temperature midpoint Tₘ, and evaluates radiation
energy at (E₀ + E₁)/2. For nonnegative endpoints the latter is
at least E₀/2. If P(Tₘ) falls below that bound, a strongly
absorbing group cannot stay near thermal equilibrium in this
discretization.

In [shell 14](check-x1/shell14.csv), group 5 (24.59–54.42 eV)
has E₀ / (2 P(Tₘ)) = 1.01091 on the 3804.89 s proposal at 280.
The actual energy row extrapolates to a negative root with other
terms frozen. A [separate group audit](../checked/guard.csv)
confirmed the rejection. Halving the duration restores feasibility.
Even there the accepted first stage has an endpoint energy only
0.8332 times P(T₁). At the final clock the [last quarter
step](check-x4/shell14.csv) has a first-stage endpoint ratio of
0.9917. The final BDF solve is fully implicit and follows the
thermal field closely in this shell.

## One-step interpolation experiment

In a separate process start at 279. Freeze Titan's existing
thermal energy mask at the initial state for the proposed first
stage duration. For those shells only, use the fraction

    w = (P(Tₘ) − P(T₀)) / (P(T₁) − P(T₀))
    Eₘ = (1 − w) E₀ + w E₁

for groups 2–6. Here T₁ and E₁ denote the trial first-stage
endpoint. This preserves a constant energy and interpolates a
thermal trajectory exactly in real arithmetic. The weights are
computed inside the residual, including the derivatives with respect
to temperature. The energy storage, IR angular solution, BDF stage,
reaction network and step limits are unchanged. The frozen
positivity test uses w in the absorption slope in place of 1/2.
The old opacity itself remains in the physical equations.

When the endpoint Planck contrast is no greater than the square
root of machine epsilon, use the arithmetic mean. This avoids
division by zero and loss of relative precision in a secant.
The neglected curvature for a smooth thermal trajectory is then
of roundoff scale. The tests include adjacent floating-point
temperatures, vanishing band energies, heating, cooling and a
finite-difference check of the derivative. There is no claim
of uniform derivative accuracy at the fallback boundary or
for a strongly nonthermal field.

The [new proposal](thermal/midpoints.csv) passes the original
0.005 guard with no positive excess in any of the 500 non-IR
rows. Its [curvature score](check-thermal/errors.csv) is 0.621
against a limit of 1.2. In [shell 14](check-thermal/shell14.csv)
the group 5 weight is 0.66170. The first-stage endpoint is
1.03442 × 10⁻⁷ erg cm⁻³, within 3.28 × 10⁻⁷ relative of P(T₁).
The [joint energy remainder](check-thermal/closure.csv) is
−7.76 × 10⁻⁸ of escaping H₂ energy. Cancellation of the gas and
continuum terms still limits what the joint test proves.

This is a numerical trial. The existing thermal mask uses total
radiation, so membership alone does not establish thermalization
of each group. In particular, illumination, sharp fronts, flux
bounds, and the quality of the individual exchanges need testing
before considering general use. The new endpoint is one original
half-step beyond the clock of 280. Comparing it directly to that
checkpoint would confound numerical error and physical evolution.

## Reproduction

Use the [mixed setup](../../README.md#reproduction) with the pinned
one-thread Julia command and the release of the scripts containing
these tables. Run from the repository root under Bash. Use fresh
output paths. The standalone observer writes converged stage data
even on rejected attempts. It returns the original stage result.
The thermal experiment writes its own method and parent hashes,
which the ordinary checkpoint verifier rejects.

```bash
v="$p/early280/leg"
b="$p/early280/hot"
export PYTHONPATH=test:scripts
"${j[@]}" test/test_thermal_midpoint.jl
{ head -1 "$v/steps.csv"; tail -6 "$v/steps.csv"; } > "$OUT/reference.csv"
cmp "$OUT/reference.csv" "$b/ref/steps.csv"
obs=(-L scripts/mixed_energy_observer.jl -L scripts/observe_hot_stages.jl)
"${j[@]}" "${obs[@]}" scripts/observed/ir_mixed_trial.jl \
    "${inputs[@]}" "$v/checkpoint-274" 280 "$OUT/x1"
for n in 2 4
do
    "${j[@]}" -L scripts/ir_refine_restart.jl "${obs[@]}" scripts/ir_mixed_trial.jl \
        "$b/ref/steps.csv" "$n" "${inputs[@]}" "$v/checkpoint-274" "$((274+6*n))" "$OUT/x$n"
done
"${j[@]}" -L scripts/thermal_trial.jl "${obs[@]}" scripts/observed/ir_mixed_trial.jl \
    "${inputs[@]}" "$v/checkpoint-279" 280 "$OUT/thermal"
```

Use archived runs for exact container hashes and recorded timings.
The verifier reconstructs both clock words, angular history, energy
rows and stage checks. For the full step it also compares decoded
checkpoints to the original trajectory. The shell 14 thermal
comparison independently integrates the spectrum from the group edges.

```bash
for name in x1 x2 x4 thermal
do
    bash test/verify_hot_steps.sh "$name" "$v" "$b" "$OUT/check-$name" "${j[@]}"
    diff -r "$b/check-$name" "$OUT/check-$name"
done
t="$OUT/hot-refinement"
python3 -B test/compare_ir_trials.py "$b/x1" "$b/x2" 2 6 "$t" "$b/x4"
python3 -B test/compare_ir_trials.py --refinement-work "$b/x1" "$b/x2" "$b/x4" 1 "$t/timing.csv"
python3 -B test/compare_ir_phase.py "$b/check-x1/states.csv" "$b/check-x2/states.csv" 2 "$t/phase.csv"
python3 -B test/compare_ir_phase.py "$b/check-x2/states.csv" "$b/check-x4/states.csv" 2 "$t/fine-phase.csv"
python3 -B test/check_lw_temperature.py 200 "$v" "$b/x1" "$b/x2" "$b/x4" "$t/thermal.csv"
python3 -B test/compare_hot_stages.py "$b/check-x1" "$b/check-x2" "$b/check-x4" "$t/central.csv"
diff -r "$b/refinement" "$t"
```
