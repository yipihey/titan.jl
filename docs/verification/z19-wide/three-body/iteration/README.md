# Predicting the next H₂ radiation field

Two independent replays started from Run 56 checkpoints 155 and 159.
For each, the control recovered the full saved endpoint exactly.
The trial reached the same two-part time with no retries. Neither
trial wrote a checkpoint or changed the running solver.

| Step | Predictor | Gas solves, TR + BDF | Transfers | Newton | GMRES | Energy imbalance (erg) |
|---:|---|---:|---:|---:|---:|---:|
| 156 | Current | 14 + 15 | 31 | 114 | 4,232 | +4.9772e40 |
| 156 | Secant | 8 + 9 | 19 | 85 | 3,034 | +4.9850e40 |
| 160 | Current | 17 + 17 | 36 | 106 | 3,946 | +3.1413e40 |
| 160 | Secant | 10 + 10 | 22 | 76 | 2,781 | +3.0584e40 |

Both controls start with an empty line cache. The continuous run
reused one transfer on each step. The first control includes 382 s
of compilation. In the [warm pair](comparison.csv) at step 160, wall
time fell from 196.8 to 134.3 s and cumulative allocations from 7.93
to 5.53 GB. These single measurements do not establish sustained
throughput or peak memory.

## What is predicted?

The [probe](../../../../../scripts/cloud_line_iteration.jl) installs
a process-local hook into the pinned stage solver. After each gas
solve, recompute transfer and retain each shell's signed difference
between the fresh luminosity increment and the held gas loss in
erg/s. Multiply by the stage coefficient in seconds and divide by
shell mass times sound speed squared. The maximum absolute value
must equal the existing thermal error exactly.

Given this vector r and the previous one p, choose a to minimize
the Euclidean norm of r + a(r − p). This gives a = −r⋅(r − p) /
‖r − p‖². Apply that scalar to the difference of the last two fresh
fields to predict the next held coefficients. Combine the effective
escape and intensity coefficients directly and the signed continuum
absorption per unit mass. Use the latest spin fraction as the initial
guess. If the denominator vanishes, the scalar or coefficients are
nonfinite, or either nonnegative coefficient becomes negative, use
the fresh field. History is local to one attempted stage.

An extrapolation cannot give acceptance. Once a predicted field
meets the two original tests, solve the gas again using unmodified
transfer coefficients and refresh the radiation once more. The
[iteration history](iterations.csv) verifies the acceptance path.
At both trial steps the final relative power and thermal mismatches
are below 1.31e−7 and 3.58e−7 respectively, against the original
1e−6 limit. No change to line quadrature, chemistry, local equilibrium,
the timestep controller or the running simulation enters the trial.

## State differences and limits

| Step | Maximum absolute ΔT (K) | Maximum absolute Δu (cm/s) | Maximum absolute composition change | Fractional change in escaped H₂ energy |
|---:|---:|---:|---:|---:|
| 156 | 2.1083e−4 | 0.00508 | 6.34e−9 | +9.96e−8 |
| 160 | 3.6674e−4 | 0.00751 | 5.44e−9 | +2.19e−8 |

The centre also changes by +3.6674e−4 K at step 160.
[Two half steps](../../ref160/README.md) change the central temperature
by −0.301 K and the escaped energy by −2.63e−4 relative. These are
single-step comparisons. A predictor can also change subsequent
step proposals. Test longer matched intervals, earlier thin gas,
deeper line trapping, failed predictions, restarts and rejection
paths before selecting a production policy.

## Additional checkpoints

The [additional comparisons](survey/comparison.csv) used the same
solver hook and [acceptance audit](survey/iterations.csv). Controls
matched the four archived states exactly. All four trials reached
the same times with no retries. At step 104 both stages converge
before any prediction is attempted. Its control includes compilation.

| Step | Transfers, control → trial | GMRES, control → trial | Wall seconds, control → trial | Maximum absolute ΔT (K) |
|---:|---:|---:|---:|---:|
| 104 | 6 → 6 | 801 → 801 | cold → 39.8 | 0 |
| 140 | 8 → 10 | 1,812 → 1,605 | 78.2 → 73.9 | 3.53e−5 |
| 145 | 12 → 12 | 2,541 → 2,496 | 108.5 → 107.6 | 7.93e−5 |
| 170 | 30 → 23 | 3,483 → 2,882 | 176.3 → 141.8 | 9.52e−4 |

The extra unmixed solve can raise the transfer count when the
ordinary iteration already converges rapidly. The largest absolute
fractional change in escaped H₂ energy over all six comparisons
was 9.96e−8. The total signed imbalance can change in either
direction. At 170 it increased from 8.397e39 to 8.533e39 erg, with
1.429e44 erg escaped. These samples support further trials in
expensive stages. They do not establish a universal switch point.

## Reproduce

Use the pinned [solver, manifest and execution environment](../../README.md)
and the [step 161 prefix](../thick/README.md#reproduce). Run these
commands from the verification checkout. The project supplying Titan
must be 6bb989bcb042146bcce9dcf988691628e89d4d52.

```sh
d="$check/through-161"
out="$check/line-iteration"
python3 -B scripts/cloud_prefix.py "$RUN" 161 "$d"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  test/check_line_iteration.jl "$TABLES"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/cloud_line_iteration.jl "$TABLES" "$RUN" "$d/prefix.sha256" "$out" 156 160
python3 -B test/check_line_iteration.py "$RUN" "$d" "$out"
b=docs/verification/z19-wide/three-body/iteration
cmp "$out/iterations.csv" "$b/iterations.csv"
cut -d, -f1-24 "$out/comparison.csv" > "$out/states.csv"
cut -d, -f1-24 "$b/comparison.csv" | cmp - "$out/states.csv"
```

For the survey use the [step 170 prefix](../trapping/README.md#reproduce).

```sh
d="$check/through-170"
out="$check/line-survey"
python3 -B scripts/cloud_prefix.py "$RUN" 170 "$d"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/cloud_line_iteration.jl "$TABLES" "$RUN" "$d/prefix.sha256" "$out" 104 140 145 170
python3 -B test/check_line_iteration.py "$RUN" "$d" "$out"
cmp "$out/iterations.csv" "$b/survey/iterations.csv"
cut -d, -f1-24 "$out/comparison.csv" > "$out/states.csv"
cut -d, -f1-24 "$b/survey/comparison.csv" | cmp - "$out/states.csv"
```
