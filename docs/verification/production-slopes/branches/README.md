# Which radiation derivatives are sensitive to the interpolation branch?

The D1 cloud discrepancy depends on the choice of limiter at
almost flat profiles. The thermal derivative of the separate
ionization-front problem still needs investigation. We changed
no production equation, test threshold or solver input.

## Cloud

On solver `a405154dbba388f4fdc90e462087c70ffc474464` build the
100-zone D1 ABN02 fixture and take the two prescribed steps.
The [previous analysis](../README.md) located the terms. This
[experiment](../../../../scripts/cloud_limiter_probe.jl) keeps them
all, including the angular moment solution. It changes how finite
differences traverse the switches in those terms.

| Row | Ordinary | Work branch only | Bézier branch only | Both |
|---|---:|---:|---:|---:|
| Group 1 energy | 1.58e−6 | 1.90e−9 | 1.58e−6 | 1.90e−9 |
| Group 2 flux | 3.46e−4 | 3.46e−4 | 1.43e−9 | 1.43e−9 |
| Group 4 flux | 1.10e−4 | 1.10e−4 | 1.27e−12 | 1.27e−12 |

For each node take its best relative error among the seven
ordinary spacings and then the worst over all 101 nodes.
[cloud.csv](cloud.csv) includes the adjacent-pair criterion and
the direction shifted by π/2. For the additional direction the
largest discrepancy for group 2 flux falls from 0.01337 to
4.49e−9. Across the two directions the largest adjacent-pair
error with both extensions is 3.35e−8 or less. Neither extension
in isolation recovers all three rows.

At zero displacement, record the scalar values seen by the full
automatic derivative path. Its product must reproduce the ordinary
Jacobian product exactly. In a separate Float64 evaluation use the
same donor, extrema and selected endpoint when clamped. At slope
extrema use zero if the base operator chose zero. On a same-sign
pair of differences x,y with harmonic weight a, set

```text
H = xy / [ay + (1−a)x]
q = ay / [ay + (1−a)x]
P = x q² / a + y (1−q)² / (1−a).
```

Then P = H and ∂P/∂q = 0. Hold q fixed while varying x, y and a.
This retains the first derivative including the optical depth
weight, even though the finite perturbation can switch signs.
Evaluate P as differences from its base value added to the original
H to preserve zero displacement. The extension avoids a pole at
opposing perturbed slopes. For van Leer take a = 1/2. The Bézier
source controls use the local optical intervals. Neither the
perturbed variables nor the FD result use AD partials.

All six checks of the base residual (three extensions and two
directions) changed zero entries. The [local tests](../../../../test/test_cloud_limiter_probe.jl)
also compare the derivatives of the two formulas for either sign
and slope ratios from 10⁻¹² to 10¹². Their allowance of 32 machine
epsilons is relative to the whole gradient because differentiating
the quotient can cancel a small component.

This tests the derivative of the selected branch, including the
rest of the residual. It cannot demonstrate a classical derivative
at a switch, the accuracy of the closure, or convergence across
a switch. The extensions can leave the monotone interval. They
must never be used to advance a state. Keep the original regression
failures visible. The fixture uses analytic H₂ and a Lagrangian
grid. It cannot establish the accuracy of the time-dependent IR
solution in the z = 19 run.

## Ionization front

The [ionization-front experiment](../../../../scripts/front_roundoff.jl)
leaves all production values and automatic derivatives untouched.
For every point of the production five-point stencil it compares
the six actual stored chemical fractions in each zone with the
[256-bit normalization](../../../../scripts/front_thermal.jl) of
the same Float64 input and perturbation. The published fixture is
in the interior of each simplex. No seeding or trace guards apply.

For each pair a,b let z = 1 − a − b. The changes da and db are
actual minus high-precision values. The differential of log(a/z)
is da/a + (da+db)/z. Divide by the derivative of the log positive
weight function to convert it back to a displacement in Newton
coordinates. Do the same for b. Call the resulting vector δ.
At each probe point x estimate the rounding contribution by

```text
[R(x + m δ) − R(x − m δ)] / (2 m)
```

This estimates only the effect of rounding the fractions.
It includes the full reaction, opacity and transport response.
It does not remove rounding in those operations. The correction
uses Float64 residuals, independently of the AD product.
Use powers of two to avoid extra scaling roundoff. For weights of
order unity and roundoff near machine epsilon ε, balancing
relative sampling error 1/m with central truncation (m ε)² would
give m near ε^(−2/3). In this fixture inverse normalization amplifies
some displacements to about 5×10⁻¹¹. We instead check m = 2¹²,
2¹⁸, 2²⁴ over a factor 4096, keeping the largest trial displacement
below 0.001 and retaining every result. The scale comparison is
empirical and provides no general bound.

[front.csv](front.csv) reports the largest best error and largest
adjacent-pair error. Each uses the same six spacings and original
denominator. 'all' includes 101 nodes times 42 equations with
convection off and 43 with it on. Node pairs denote (equation,
node). 'flagged' uses the ordinary 10⁻⁶ and 10⁻⁵ criteria before
the production cancellation exception.

With convection off the worst temperature node stays at 15.
The raw best error is 6.513×10⁻⁹. All three correction factors
bring it to about 2.324×10⁻⁹, above 2×10⁻⁹. The adjacent pair
worsens from 7.946×10⁻⁹ to 1.306×10⁻⁸ against 10⁻⁸.
With convection on the original direction has two flagged rows.
Removing the estimated rounding contribution leaves the velocity
at 36 flagged. Counting exceptions is sensitive to the evaluation
of the stencil even on the same fixture.

## Reproduction

Use Julia 1.12.6 with one thread, Python 3.12.7 and the clean solver
above as `SOLVER`. Work from the verification checkout. Use a fresh
`OUT`. Each Julia call runs in its own process. The cloud script
installs two more specific methods in that process only.

```bash
set -eu
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
mkdir "$OUT"
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER")
"${j[@]}" test/test_cloud_limiter_probe.jl
"${j[@]}" scripts/cloud_limiter_probe.jl "$OUT/limiter.csv"
"${j[@]}" scripts/front_roundoff.jl "$OUT/raw.csv"
python3 -B scripts/derivative_probes.py cloud "$OUT/limiter.csv" > "$OUT/cloud.csv"
python3 -B scripts/derivative_probes.py front "$OUT/raw.csv" > "$OUT/front.csv"
for name in front cloud
do
    cmp "$OUT/$name.csv" "docs/verification/production-slopes/branches/$name.csv"
done
python3 -B test/test_production_slopes.py
```

The recorded cloud experiment used a separate process to build
the fixture and run the original `_nkgate`. It passed a local
Julia serialization of the tuple returned by `_state_abn02(nz=100,nsteps=2)`
as the second argument to the probe. The three ordinary errors
match the original gate exactly. The command above rebuilds the
same fixture from source. Do not deserialize untrusted files.
