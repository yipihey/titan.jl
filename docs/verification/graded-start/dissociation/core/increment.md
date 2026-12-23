# A separate H₂ reaction increment at the hot-core crossing

The [source audit](README.md) found that reporting the chemical rate
from the rounded state can give the wrong sign. Here a scalar implicit
solve recovers net destruction on both grids. It uses the existing
kinetics with the accepted flow, other abundances, temperature, shielding
and radiation held fixed at each stage. It neither enforces equilibrium
nor changes a checkpoint.

## Stage equation

Let M be the new gas mass, H the history value of mass times H₂
fraction, A the net tracer inflow including mixing in g/s and h the
stage duration. Store the chemical increment q in units of M. Then

    p = (H + h A) / M
    x = p + q
    x_eval = θ x + (1 − θ) x_initial
    q = F(q) = h (M_eval / M) dxH₂/dt(x_eval)

Here x is the fraction of hydrogen nuclei bound in H₂. The midpoint
stage uses θ = 1/2, h = γ Δt and H = M₀ x₀. The second stage uses
θ = 1, h = C₂ Δt and H = Mγ xγ + B (Mγ xγ − M₀ x₀). The first
stage correction therefore changes the second stage history. Between
substeps we restart the diagnostic from each actual replay state.
This measures local sensitivity and excludes accumulated feedback.

The reference calculation solves the scalar equation at 128 and 256
bits. It uses the derivative estimated over one Float64 spacing in
x_eval and four chord iterations. Each stage must satisfy
|F(q) − q| ≤ eps(Float64) |q|. The incoming states and physical inputs
have the precision limitations described in the [source audit](README.md).
No source inferred from the final abundance is used as a target.

The Float64 trial starts at q₀ = x_saved − p. It evaluates

    q₁ = q₀ + (F(q₀) − q₀) / (1 − F′(q₀))

using the actual stage rate and a centered derivative of the six
molecular channels. The sampling distance is the smaller of xH₂
and neutral H times the cube root of machine epsilon, balancing the
quadratic finite-difference error against roundoff divided by the
distance. A second calculation halves this distance. Both require
interior compositions and locally restoring kinetics. This path
is an offline experiment and has no production fallback.

## Results

Each original step reproduced its archived endpoint exactly. The table
integrates (1 + B) Mγ qγ + M₁ q₁ over all substeps and cells in the
common central sphere, then divides by the final gas mass. Intervals
differ between grids. Compare subdivisions within a row.

| Grid and step | One step | Two substeps | Four substeps |
|---|---:|---:|---:|
| [101, 638](coarse/increments.csv) | −9.26415e−5 | −9.22599e−5 | −9.21639e−5 |
| [137, 636](fine/increments.csv) | −1.09811e−4 | −1.09432e−4 | −1.09337e−4 |

At all 42 stage and shell combinations the two wider calculations
agree in the increments when rounded to Float64. The largest absolute
stage error |F(q) − q| in those solves is 3.38e−23. Across both
stencil widths the [coarse](coarse/linear.csv) and [fine](fine/linear.csv)
Float64 trials differ from the reference by at most 1.45e−15 in q
and 1.23e−10 relatively. The latter measures the increment, not the
raw rate at a rounded state.

This result does not independently establish the accuracy of the
abundance. In a stiff shell q₀ already contains much of the answer
through the observed abundance change and transport. The small
corrections demonstrate that nearby conditional solutions exist.
The independent storage of q preserves their source information.
Re-evaluating kinetics on rounded x discards it again. The next check
must allow the coupled species to respond, particularly HD exchange.
Thermal feedback, transport feedback and total energy remain untested.

## Reproduce

Use the [same original projects and tables](README.md) and fresh
output paths. The scripts do not write to the source runs.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --project="$SRCF" --startup-file=no --compiled-modules=existing scripts/graded_increment.jl "$LIT" "$F" "$OUT/coarse" 638 1 2 4
julia --project="$SRCJ" --startup-file=no --compiled-modules=existing scripts/graded_increment.jl "$LIT" "$J" "$OUT/fine" 636 1 2 4
python3 -B test/test_graded_increment.py
```

The test uses the checked-in increments.csv and linear.csv together
with the independently captured front.csv, clocks and shell budgets
from the earlier replay. Stage shifts are measured in spacings of
the saved end-of-stage abundance. The linear trial records corrections
in absolute abundance and raw sources in stage increment units.
