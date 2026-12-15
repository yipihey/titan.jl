# What sets the central LW energy at step 93?

The [previous replay](../README.md) found that solving the material
equations can move the weak Lyman–Werner (LW) group off its own
solution. Three separate tests examine the duration, the particular
rows responsible for the change and the response of the cloud. This
directory contains independent branches from Run 66. None supplies
a state to the reference simulation.

## Fixed material and a signed endpoint

Use the final recorded trapezoidal (TR) material state of step 93.
Keep all other groups, the material, previous state and grid fixed.
Solve for 100 radiation energies and 101 face fluxes including the
angular response. The independent variables for the interior
energies are the sums of old and new energies. This permits a
negative reconstructed endpoint while keeping the TR evaluation
positive. Each probe starts anew from the recorded guess.

Divide the TR duration of 1.5451250523885815 × 10¹⁰ s by powers
of two. This is a conditional equation test. The held gas is not
a solution at the new times. The range samples both the original
regime and convergence towards the old energy at short durations.
The sample spacing does not locate a positivity threshold.

| Divisor | TR duration (s) | Original source | Matched source |
|---:|---:|---:|---:|
| 1 | 1.545 × 10¹⁰ | −1.864831 × 10⁻²³ | 2.12137 × 10⁻²⁴ |
| 2 | 7.726 × 10⁹ | −1.864785 × 10⁻²³ | 2.08138 × 10⁻²⁴ |
| 4 | 3.863 × 10⁹ | −1.864694 × 10⁻²³ | 2.00228 × 10⁻²⁴ |
| 256 | 6.036 × 10⁷ | −1.851962 × 10⁻²³ | −4.53023 × 10⁻²⁴ |
| 4,096 | 3.772 × 10⁶ | −1.608228 × 10⁻²³ | — |
| 65,536 | 2.358 × 10⁵ | 4.30047 × 10⁻²⁵ | 5.07697 × 10⁻²⁵ |
| 268,435,456 | 57.56 | 4.37536 × 10⁻²³ | — |

Entries are [central endpoints](sensitivity.csv) in erg cm⁻³.
The old value is 4.37957 × 10⁻²³. All restricted solves converge.
Only the first shell ever reconstructs a negative endpoint in
these tests. Matching the angular source to the material exchange
does not ensure positivity at intermediate durations. Reducing
the proposal modestly fails to remove the original negative root.
This does not prove uniqueness or determine a safe physical
timestep.

## Which rows move the central energy?

Let A be the restricted Jacobian in the solver coordinates, with
each row divided by the sum of absolute derivatives in that row.
Let e be the derivative of the reconstructed central endpoint
divided by that signed endpoint. Only its first component is
nonzero. It equals (E_old + E_new)/E_new. Solve Aᵀ z = e. For
a scaled residual perturbation b the predicted fractional central
correction is −zᵀ b. The [probe](../../../../../../../../../../../scripts/lw_duration_probe.jl)
checks the transpose solve and records each component. The
sum of absolute components bounds sensitivity to a unit maximum
scaled residual. This depends on the coordinates and row scaling.
It is neither an estimate of the actual residual nor a physical
instability rate. The storage response in the table uses z applied
to the scaled storage power, the negative of its partial derivative
with respect to log duration at fixed fields.

At the original duration this sensitivity is 3.55 × 10⁷ with the
[original source](original/0/adjoint.csv) and 5.76 × 10⁸ with the
[matched source](matched/0/adjoint.csv). Both peak at row 102.
Rows 1–100 are shell energies. Row 101 represents the symmetry
face at the origin. Row 102 is the first nonzero-radius face at
2.0871 × 10⁹ cm.

For an independent check use the single matched-source adjoint
at the final recorded material solve (solve 2) to predict the
eleven corrections in the [failed coupled replay](../coupled93/verification.csv)
(solve 1). Apply its **own** row scaling to the saved raw residuals,
including the outer boundary. The origin coefficient is zero.
These are different material states. No fit or fresh linearization
is used for individual predictions.

The [predictions](predicted.csv) reproduce every sign. The largest
individual contribution is always the flux equation on face 2.
Contributions from neighboring faces can cancel. The first prediction
is high by about 22% and the remaining ten agree within 4%. In
each case the sum from energy rows is less than one millionth of
the observed increment in magnitude. The central energy is where
the error appears. The measured driver of the correction is the
thin flux relation. This finding concerns the matched-source
experiment at 93. It does not establish the cause of every failed
step.

## Evolving the whole cloud over the same duration

Resume the native step 92 checkpoint twice with the original source
and controller. Cap the proposed durations at halves or quarters of
the accepted 2.6376934547137672 × 10¹⁰ s. Allow further reductions.
Both runs land exactly on every requested subinterval without a
retry. The [independent replay](check/checked.csv) verifies both
clock words, method and input digests, the angular history and
material states from the seed through every stored step. The
reference, two halves and four quarters end at the same time.
Step numbers below 97 in these directories are local to their
respective branches.

| At the end of the interval | Original | Two halves | Four quarters |
|---|---:|---:|---:|
| Newton iterations | 22 | 63 | 126 |
| GMRES iterations | 541 | 1,709 | 3,555 |
| H₂ transfers excluding cache hits | 5 | 11 | 21 |
| Sum of absolute adjusted imbalances / escaped energy | 8.13 × 10⁻⁶ | 2.65 × 10⁻⁶ | 1.69 × 10⁻⁶ |
| Central temperature (K) | 522.6421 | 522.6728 | 522.6812 |
| Central LW energy (erg cm⁻³) | 3.73 × 10⁻²⁴ | 1.61 × 10⁻²³ | 4.40 × 10⁻²³ |
| Peak LW energy (erg cm⁻³) | 7.37 × 10⁻²³ | 1.99 × 10⁻²³ | 1.44 × 10⁻²² |
| Shell of the peak | 49 | 4 | 15 |
| Thin faces above flux bound | 3 | 0 | 0 |
| Largest normalized thin flux defect | 1.005 | 1.54 × 10⁻⁷ | 1.34 × 10⁻⁴ |

The [half](base2/93/cost.csv) and [quarter](base4/93/cost.csv)
runs took 552 and 709 s of measured step time including 399 s
of compilation each. Peak process RSS was 6.58 and 6.66 GB.
The original interval had a warm transfer cache. Compare counts
before drawing timing conclusions.

The [maximum relative temperature difference](check/matched.csv)
falls from 7.92 × 10⁻⁵ for original versus half to 1.88 × 10⁻⁵
for half versus quarter. The corresponding relative differences
in integrated H₂ escape are 2.83 × 10⁻⁴ and 6.74 × 10⁻⁵ in
magnitude. These trends support further time refinement of the gas.
They do not establish accuracy of the radiation field. The maximum
pointwise LW difference **increases** from 5.95 × 10⁻²³ to
1.30 × 10⁻²² erg cm⁻³. Passing the [flux bound](check/band.csv)
is insufficient for the weak group.

### Local power scale

On a fully thin face the flux equation requires F = c h E_upwind
for the zero incident LW dipole. The [endpoint profiles](check/thin.csv)
use the solver's angular sweep, not a new transport step. Divide
the absolute flux defect by the largest of the two adjacent cE
values and |F|. Also multiply the signed flux defect by face area
and compare this power to the net material source qV in the adjacent
inner shell. This is a sensitivity diagnostic for an algebraic
constraint. It is **not** an extra source to add to an energy ledger.

At the [central shell's outer face](central.csv) the original step
92 already has a defect of −26.66 erg s⁻¹ against qV of
0.01744 erg s⁻¹. At the common final clock the defect is +0.0640,
+0.486 and −21.67 erg s⁻¹ respectively. Local qV is about 0.0216
erg s⁻¹ in all three cases. Even the largest of those three local
dimensionless defects is only 3.00 × 10⁻⁷. A small value relative
to cE can still overwhelm the source associated with a small
physical dipole. The seed itself requires scrutiny. Refinement
from this checkpoint alone cannot settle an earlier inconsistency.

Across the [130 stored endpoints](history.csv) the first face
outside the origin has opposite signs of flux and angular target
at 20 steps. At 56 steps the difference exceeds the magnitude of
the stored flux. Both comparisons first trigger at step 67. They
use no fitted threshold and are sensitive to tiny fluxes. They do
not imply that all earlier steps are accurate. The two clocks
checked independently here (92 and 93) reproduce the central
defects in the [existing flux history](../../../faces.csv.gz).

## Reproduction

Use the [pinned environment](../../README.md#reproduction), including
the unpacked series and native checkpoints from that page. Use fresh
output directories. Each run needs a separate process with one Julia
thread and one BLAS thread. For the independent native reader install
h5dump. Run from the verification checkout.

```bash
set -eo pipefail
m="$l/moments"
g="$m/duration"
inputs=("$TABLES" "$Y" "$pin" "$OUT/schedule.csv")
"${j[@]}" test/check_lw_duration.jl "${inputs[@]}" "$series" "$OUT/check" 93 "$g/base2/93" "$g/base4/93"
diff -r "$g/check" "$OUT/check"
PYTHONPATH=test:scripts python3 -B test/check_lw_duration.py "$g" "$m" "$series" "$OUT/audit"
for t in central sensitivity predicted history; do cmp "$g/$t.csv" "$OUT/audit/$t.csv"; done
```

To regenerate, use a new OUT with the same setup, then create the
temporary stage data with `scripts/cloud_stream_newton.jl --lw` per
the [parent instructions](../README.md#reproduction). Deserialize
only those locally generated files. Reuse the input variables above.

```bash
args=("$TABLES" "$Y" "$pin" "$trace")
"${j[@]}" scripts/lw_duration_probe.jl "${args[@]}" "$OUT/original" original 93 0 1 2 4 6 8 10 12 16 20 24 28
"${j[@]}" scripts/lw_duration_probe.jl "${args[@]}" "$OUT/matched" matched 93 0 1 2 8 16
for source in original matched; do diff -r "$g/$source" "$OUT/$source"; done
for n in 2 4; do
    "${j[@]}" scripts/cloud_stream_subdivide.jl "${inputs[@]}" "$series" "$OUT/base$n" "$n" 93
    cmp "$g/base$n/93/steps.csv" "$OUT/base$n/93/steps.csv"
done
"${j[@]}" test/check_lw_duration.jl "${inputs[@]}" "$series" "$OUT/check" 93 "$OUT/base2/93" "$OUT/base4/93"
diff -r "$g/check" "$OUT/check"
PYTHONPATH=test:scripts python3 -B test/check_lw_duration.py "$OUT" "$m" "$series" "$OUT/audit"
for t in central sensitivity predicted history; do cmp "$g/$t.csv" "$OUT/audit/$t.csv"; done
```

## Reproduction

Use the [pinned environment](../../README.md#reproduction), including
the unpacked series and native checkpoints from that page. Use fresh
output directories. Each run needs a separate process with one Julia
thread and one BLAS thread. For the independent native reader install
h5dump. Run from the verification checkout.

```bash
set -eo pipefail
m="$l/moments"
g="$m/duration"
inputs=("$TABLES" "$Y" "$pin" "$OUT/schedule.csv")
"${j[@]}" test/check_lw_duration.jl "${inputs[@]}" "$series" "$OUT/check" 93 "$g/base2/93" "$g/base4/93"
diff -r "$g/check" "$OUT/check"
PYTHONPATH=test:scripts python3 -B test/check_lw_duration.py "$g" "$m" "$series" "$OUT/audit"
for t in central sensitivity predicted; do cmp "$g/$t.csv" "$OUT/audit/$t.csv"; done
```

To regenerate, use a new OUT with the same setup, then create the
temporary stage data with `scripts/cloud_stream_newton.jl --lw` per
the [parent instructions](../README.md#reproduction). Deserialize
only those locally generated files. Reuse the input variables above.

```bash
args=("$TABLES" "$Y" "$pin" "$trace")
"${j[@]}" scripts/lw_duration_probe.jl "${args[@]}" "$OUT/original" original 93 0 1 2 4 6 8 10 12 16 20 24 28
"${j[@]}" scripts/lw_duration_probe.jl "${args[@]}" "$OUT/matched" matched 93 0 1 2 8 16
for source in original matched; do diff -r "$g/$source" "$OUT/$source"; done
for n in 2 4; do
    "${j[@]}" scripts/cloud_stream_subdivide.jl "${inputs[@]}" "$series" "$OUT/base$n" "$n" 93
    cmp "$g/base$n/93/steps.csv" "$OUT/base$n/93/steps.csv"
done
"${j[@]}" test/check_lw_duration.jl "${inputs[@]}" "$series" "$OUT/check" 93 "$OUT/base2/93" "$OUT/base4/93"
diff -r "$g/check" "$OUT/check"
PYTHONPATH=test:scripts python3 -B test/check_lw_duration.py "$OUT" "$m" "$series" "$OUT/audit"
for t in central sensitivity predicted; do cmp "$g/$t.csv" "$OUT/audit/$t.csv"; done
```
