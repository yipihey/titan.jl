# Keeping LW accurate while reducing the cost of Newton corrections

Use the ordinary 10⁻⁸ residual test for all six continuum groups.
In the [original cloud histories](../README.md), changing only the
Lyman–Werner (LW) test would have saved zero of 6,011 corrections.
The next band down accounted for 894 of 898 last corrections.
The solver can reuse some factorizations across corrections while
continuing to recompute all the transport and material residuals.

[Guarded history](final/summary.csv) · [Step costs](final/steps.csv) ·
[Matched times](final/common.csv) · [LW pulse](compare-flash/illumination.csv) ·
[Timing pairs](performance.csv) · [Process costs](runtime.csv)

## What the continuous comparison shows

From Run 69 checkpoint 260, use the [original physical inputs](../README.md#what-the-experiment-measures),
100 moving shells and a 0.20 limit on mechanical changes. Compare
three independent calculations through 280,078.94998916204 s.
All used 127 accepted steps, 255 line passes, 996 corrections and
zero rejected attempts. Both reuse variants required 737 matrix
builds instead of 996, a 26.0% reduction. Neither needed a retry.
The two variants agree byte for byte at every step in saved state,
step decisions, Newton history and reuse decisions. Their provenance
hashes differ. The pulse below explains why the guard still matters.

The [breakdown](rows.csv) classifies each correction by its largest
residual before the update. Of 259 reused solves, 257 were led by
group 2 (0.7551–11.2 eV, row 13) and two by LW (row 14). LW alone
failed zero times in each cloud history. With the pulse and fresh
matrices it alone failed four times. At all four the LW score was
above 10⁻⁶. That looser tolerance would still have saved no iterations
on this path. The counts describe recorded iterates, without making
predictions about other Newton paths.

Against the [fresh reference](final/common.csv), only seven accepted
times match in both words of the compensated time. Avoid matching by
step number. At the common endpoint the largest differences were
2.05 × 10⁻⁹ K in temperature, 1.16 × 10⁻¹³ in relative pressure,
6.49 × 10⁻⁸ cm/s in face velocity and 3.60 × 10⁻¹⁵ in the fraction
of hydrogen nuclei in H₂, all rounded upward. The `same_clock`
column also requires equality of the predictor history. No time
interpolation enters these measurements. Cumulative forward LW
destruction stayed below 4.08 × 10⁻⁶ of hydrogen nuclei per shell.
Peak normalized group and gas energy errors were below 9.85 × 10⁻⁹
and 7.12 × 10⁻⁹. The whole-cloud energy defect per step stayed below
6.34 × 10⁻¹³ of the initial thermal scale.

This comparison evolves the finite ion inventory, Newtonian gravity,
gas dynamics, the continuum and H₂ lines. It imports zero H⁻ and
H₂⁺ at the start, omits the production convection and turbulence
equations and shares the parent's temporal and spatial resolution
limitations. These differences between solvers say little about
discretization error. This is a component replay from a cloud snapshot.

A new Julia process restored guarded checkpoint 123. Every file in
steps 124–127 matched the uninterrupted guarded run byte for byte.
The two new archives total 29.26 MB compressed (113.23 MB raw).
The guarded process peaked at 1.63 GB resident and used 714 s of
user CPU. Its log spanned 1,093 s including pauses to verify and
publish the spatial runs within the four-core budget. The operating
system elapsed timer for both long processes reports less time than
their single-thread CPU totals. Use the paired timings below for
performance comparisons.

## When to reuse the matrix

The experimental moving solver accepts `reuse_tangent=true` in
`IonMotion.step`. The default is false. A cached sparse LU factorization
belongs to just one Newton solve. Start caching once the 11 material
rows and the force equation pass their usual tolerances and radiation
still fails. Scale each new right-hand side with the original row
scales, including unit scale for the logarithmic He⁺⁺ equation.
Measure convergence with the updated physical state and current scales.
The outer H₂ line passes each start with an empty cache.

Require every shell and group to stay close to its energy at
factorization, with |E − E₀| ≤ √tol min(E, E₀). At tol = 10⁻⁸ this
limits the accumulated relative displacement to 10⁻⁴. For a smooth
response with order-one curvature this puts a quadratic remainder
on the scale of the requested tolerance. Curvature can be larger.
This rule decides when to rebuild a matrix and never licenses a
larger residual. Each trial still updates the chemistry, geometry,
columns, opacities and angular factors. If the cached correction is
nonfinite, inadmissible, stalled or fails to improve the merit and
does not converge, retry with a new matrix at the same iterate.

## What happens when LW becomes important?

In an independent test, add 1.7019623043251786 × 10⁻⁹ erg cm⁻³ to
group 3 in every shell at the initial instant, leaving the initial
gas unchanged. The additional unshielded rate times the first
proposed duration (10,313.37185 s) is 0.1 if the added energy
persists. This tests a detectable chemical response. There is no
continuing source. The dark control uses the original field.

| Initial field | Method | Corrections | Factorizations | Relative H₂ loss in shell 100 |
|---|---|---:|---:|---:|
| Original | Fresh | 15 | 15 | < 10⁻¹⁵ |
| Original | Guarded | 15 | 10 | < 10⁻¹⁵ |
| Pulse | Fresh | 17 | 17 | 7.2075% |
| Pulse | Reuse with descent check only | 28 | 13 | 7.2075% |
| Pulse | Guarded | 17 | 16 | 7.2075% |

The descent test alone allows a slow sequence. In the first line pass
the LW residual was 0.487 at iteration 10 and still 0.0247 at 14,
when the fresh solution already passed. It needed 25 iterations.
The displacement test removes this penalty. Shell 99 lost 5.8806%
of its H₂ in the illuminated cases. The original and guarded methods
agreed exactly in H₂ fraction, temperature, density, pressure, face
velocity and H₂ line power in each of these two tests. Across all
groups, the largest energy and flux discrepancies divided by the
respective group peaks were below 6.95 × 10⁻¹⁷ and 4.53 × 10⁻¹⁴
([differences](compare-flash/difference.csv)). These are numerical
comparisons. This pulse cannot establish the accuracy of a time-varying
stellar radiation source or bound unresolved illumination between steps.

## Paired costs

Each [pair](times.csv) solves the same complete step with line
feedback in both orders. Retain both orders only when neither
method incurred compilation in either order. Step 42 incurred
compilation and is recorded separately. The original and illuminated
starts and steps 100 and 123 from the original trajectory qualify.
For those four distinct problems, the [solver counts](comparison.csv)
were 47 corrections with either method and 47 versus 37 factorizations.
Across both orders elapsed time fell from 60.20 to 56.52 s (6.1%)
and allocated bytes from 7.29 to 5.90 GB (19.1%). The original
start saved 10.2% in time and the illuminated start saved 2.7%.
These samples exclude initialization and output. Allocated bytes
count cumulative allocation and are different from peak resident memory.
They do not measure the speedup of a whole simulation.

A [repeat](repeat/performance.csv) from pinned Git archives produced
the same pulse files byte for byte and identical numerical comparisons
for all five step pairs. Excluding step 42 again, elapsed time fell
from 61.18 to 55.92 s (8.6%) and allocations from 7.26 to 5.86 GB
(19.2%). Two runs on a shared machine give an indication of variability.

## Reproduce

Run these commands from the verification checkout. Use new output
directories and the [parent environment](../README.md#reproduce).
The first checks the archives, reconstructs the history and pulse
diagnostics and compares the continued files. The second also rebuilds
the experimental solver from the Git repository containing the two
revisions below, runs Julia tests and fresh simulations, compares
their output and repeats the paired timings. Timing values will vary.

```bash
bash test/verify_ion_reuse.sh "$OUT/check"
bash test/verify_ion_reuse.sh "$OUT/rebuild" "$REUSE_REPO" "$TABLES"
```

The verification drivers are pinned at `39b57088`. The solver
revisions are `cb9fad90` for the original reuse attempt and
`f67d231b` for the displacement test. Both use Julia 1.12.6,
Apple silicon, optimization level 1, existing package caches,
one Julia thread and one BLAS thread. See each checkpoint for the
exact runtime and input hashes. The initial archive contains the
first history and all five single-step trials. The guarded archive
contains the second history and its cold continuation. The control
is the parent's `level1.tar.xz`.
