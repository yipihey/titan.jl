# H₂ line iteration and the weak LW band at Run 93 step 126

The [six-step test](window/README.md) follows the tighter three-field
predictor without resetting the gas and compares the total energy
imbalance and work counts.

[Results](results.csv) · [Tight comparison by field](tight.csv) · [Inputs, checkpoints and logs](line-step.tar.xz)

## Which equation sets the time error?

The original 101-shell run advanced 173,515,488.51049 s from step 125.
Replaying from that checkpoint with a fresh workspace reproduces the
full HDF5 endpoint. The normalized error is 0.57756 from density in
shell 1. The velocity contribution is 0.18648, the largest radiation
contribution is 0.00015612 and the LW group contributes 1.675 × 10⁻¹³.
The group error already uses the native additive scale of 5% of the
total radiation energy with the solver's small-energy floor. The result
only identifies the timestep constraint. It cannot assign the cost
of a Newton or GMRES correction to individual equations.

The H₂ cooling lines use an outer iteration. A gas solve holds
coefficients fixed, then a fresh transfer updates them. The stock
predictor uses a single secant direction. Compare it with the earlier
[history method](../../../../../lw-predictor/origin/chemistry/span/native/collapse/thermal/README.md)
on the thermal-correction solver. Keep the predictor offline.
It is faster by work count on this interval. Its energy closure needs
a longer test, including during dissociation and a change of optical
depth.

## Four trials with the original proposed duration

| Previous fields | H₂ tolerance | Gas solves | Transfers | Newton | GMRES | Largest accepted coupling error | Absolute imbalance / absolute boundary work |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 10⁻⁶ | 24 | 25 | 62 | 644 | 1.83 × 10⁻⁷ | 4.29 × 10⁻⁹ |
| 3 | 10⁻⁶ | 16 | 17 | 49 | 533 | 3.28 × 10⁻⁷ | 8.64 × 10⁻⁸ |
| 1 | 10⁻⁷ | 26 | 27 | 64 | 664 | 4.00 × 10⁻⁸ | 2.05 × 10⁻⁹ |
| 3 | 10⁻⁷ | 19 | 20 | 52 | 571 | 2.52 × 10⁻⁸ | 1.14 × 10⁻⁸ |

Each trial uses the same initial state including controller memory.
The factor of ten tests sensitivity to the H₂ closure criterion. Both
the integrated absolute change in shell powers relative to the total
absolute refreshed power and the largest local mismatch normalized by
shell mass times sound speed squared must pass. The Newton tolerance
and timestep estimator stay fixed. No trial retries the step. All
return the same next proposal of 130,136,616.38287 s and both parts
of the accepted clock match. Compilation and process order influence
elapsed times, so the table uses work counts. In the repeated run
the warm 10⁻⁶ solves took 84.01 s with one preceding field and
65.15 s with three, a 22.5% reduction on this step. The four trials
shared one single-thread Julia process with peak RSS 3.04 GB including
compilation. The first and repeated 10⁻⁶ trials match by h5diff on
both endpoints and byte for byte on the iteration, error estimate,
stage, conservation and radiation budget logs.

The three-field method saves 17.2% of linear iterations at the original
tolerance and 14.0% at the tighter one. Comparing predictors at fixed
tolerance, the maximum fractional temperature difference falls from
1.02 × 10⁻⁷ to 1.14 × 10⁻⁸ and the largest absolute difference in the
H₂ fraction falls from 4.53 × 10⁻¹⁰ to 7.05 × 10⁻¹¹. The columns in
results.csv instead use the original single-secant endpoint at 10⁻⁶
as a common reference. No time or spatial refinement enters these
one-step differences.

### Energy accounting

The radiation ledger adds escaped line energy to outward work while
the gas has lost the held energy. At the original tolerance the
three-field trial has a signed imbalance of −2.5126 × 10³⁷ erg. Its
escape minus held loss is −2.5173 × 10³⁷ erg. Subtracting this term
leaves a positive 1.62 × 10⁻¹⁰ of absolute boundary work. This is an
accounting decomposition. Gas and continuum residuals and roundoff
still enter the remainder. The fresh line calculation does not
retroactively change the energy in the accepted state.

### Predictor and checks

The three-field trial fits an affine combination of the newest formal
field and up to three previous formal fields. The objective minimizes
the Euclidean norm of signed, dimensionless thermal errors. Singular
values at or below matrix dimension times roundoff times the largest
singular value are unresolved. Such a history, or a prediction with
negative escape coefficients, negative intensities or nonfinite
entries, falls back to the native secant. Absorption mixes per unit mass.
The latest ortho fraction remains the seed. The history resets at each
stage. A predicted field can never supply the final accepted solve.

The driver changes prediction inside its isolated Julia process. The
configuration still names the underlying secant solver. Identify each
trial by its directory, where 3x10 means three preceding fields and a
tenfold tighter line tolerance. These trial checkpoints are separate
from the continuous cloud. Julia can warn that the observer replaces
the documentation of the instrumented error estimator.

## Reproduce

Use the verification checkout, Julia 1.12.6, solver checkout J at
`5cca66b4375fc5eb9ce5d0da346754240602c9fc` with its recorded manifest,
and the original line and CIA tables in LIT. The Python audit of
archived results needs HDF5 command-line utilities and Python 3.11
or later. Use an empty directory for work.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
d=docs/verification/pressure-precision/growth/acceleration/stages/history
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/line-step.tar.xz" -C "$work"
r="$work/line-step"
audit=(python3 -B test/check_line_history.py "$r/run" "$r/prefix.sha256")
"${audit[@]}" "$r/test" 126 1x1 3x1 1x10 3x10 | cmp - "$d/results.csv"
python3 -B scripts/compare_cloud_states.py "$r/test/1x10/ck/ck_000000126.h5" \
    "$r/test/3x10/ck/ck_000000126.h5" | cmp - "$d/tight.csv"
jl=(julia --startup-file=no -t1 --compiled-modules=existing --project="$J")
"${jl[@]}" test/test_line_history.jl "$LIT"
"${jl[@]}" test/probe_line_history.jl "$r/run" "$LIT" "$r/prefix.sha256" \
    "$work/repeat" 126 3x10 1x10 3x1 1x1
"${audit[@]}" "$work/repeat" 126 1x1 3x1 1x10 3x10 | cmp - "$d/results.csv"
```
