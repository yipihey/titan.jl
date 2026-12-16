# When does another Newton solve help?

The [local timestep comparison](adaptive/README.md) follows the same
five difficult shells on adaptive and graded time grids. It measures
errors in the integrated reaction rates and the work needed to
resolve trace He²⁺.

An optional second Newton solve recovered **16 complete TR-BDF2
steps** in the [local cloud comparison](../README.md). In three
other shells it converged to a midpoint that implies a nonpositive
internal abundance. Keep rejecting those steps. The 110 remaining
endpoint failures all have negative history in one charge reservoir
and insufficient production to restore it at the independently
computed comparison states.

These are local chemistry experiments at fixed density, temperature,
radiation and exterior columns. Each case uses one archived cloud
profile and the duration of the preceding step. They isolate the
kinetics from advection, radiation feedback and the energy equation.
They do not advance the flagship trajectory.

## Retry the same equations

The local solver in `scripts/primordial_trbdf2.jl` first tries the original Newton
iteration. After a convergence failure, use a second starting point
from the positive input at the beginning of the step. Count the
nuclei in H⁻ and H₂⁺ as free neutral hydrogen in the guess. Set the
electron guess to H⁺ + D⁺ + He⁺ + 2 He²⁺ in number densities. Both
molecular ions still follow the implicit rate equations at every
iteration. Their old densities and the signed BDF history are unchanged.

For the He²⁺ Newton direction use the logarithm of the ratio

    [j/h + L + max(−j*,0)/h] / [P + max(j*,0)/h]

where j is the trial number density, j* its history, h the implicit
stage duration, P production and L loss. Moving a negative history
to the left preserves the equation and allows a positive ratio.
Keep the dimensional equation if either side is outside the log
domain. If the ratio overflows or underflows use the difference of
the two logs. This changes how a large multiplicative correction
is proposed. The original scaled residuals still govern descent
and termination. Verify all original balances once more at the
solution. No abundances are clipped.

| Original result | Cells | Resolved by retry | Nonpositive internal | Endpoint failure |
|---|---:|---:|---:|---:|
| Midpoint failure | 7 | 4 | 3 | 0 |
| Nonpositive internal | 510 | 0 | 510 | 0 |
| Endpoint failure | 122 | 12 | 0 | 110 |

The 16,846 earlier successes were outside this replay. In the 639
cases above all five backward Euler integrations with 1, 2, 4, 8
and 16 equal steps completed, including all 29 previously failed
attempts. The earlier successful stages reproduced their original
densities, flux checks and work counts. Retry work counters describe
the successful solve and exclude the failed first attempt.

Separately, 15 hot cells lacked a converged starting inventory in the
previous reconstruction. Initializing the two missing storage terms
to zero, as in the [LW experiment](../../../lw-predictor/cell-lag/README.md),
allowed both methods to finish in all 15. This assumption preserves
the archived charge and nuclear totals. It cannot recover the missing
history or validate the extrapolated high-temperature rates. The
[summary](summary.csv) labels these starts `zero` and the reconstructed
ones `steady`.

## What the endpoint needs

Write each balance as y + h L = y* + h P with y positive and L ≥ 0.
If y* is negative, h P must exceed |y*| even before any losses. Test
the ratio h P / |y*| using the actual signed BDF history, h = C₂ Δt
and the partners from each of the five independent backward Euler
solutions at the same final clock.

* In 22 cases He²⁺ production supplies at most 1.03 × 10⁻⁷ of the
  deficit over all five refinements.
* In 88 cases the sum H⁺ + H₂⁺ + D⁺ has negative history. Summing
  the balances first cancels rapid charge transfer with D and HD.
  The remaining production consists of atomic H and D ionization
  and the reverse reactions of mutual neutralization and dissociative
  recombination. It supplies 0.112 to 0.737 of the deficit.
* Counting only H⁺ + H₂⁺ gives ratios of 3.53 × 10⁸ to 2.99 × 10⁹.
  Most of this production just transfers existing charge from D⁺.
  Treating it as a source of new charge gives a misleading diagnosis.

These are necessary conditions at the sampled partners. Different
partner concentrations could change the rates. This test cannot rule
out every positive root of the full system.

## Temporal accuracy

The largest 8-to-16 change in free electrons is 7.61 × 10⁻¹⁴ per
H nucleus. In the central shell at 234 the electron density itself
changes by 7.22% relative to the 16-step value. Small absolute errors
alone do not certify the rates that depend on electrons.

The [deep refinement](steps.csv) follows the three largest relative
8-to-16 differences for electrons, He⁺ and He²⁺ and the two highest
production ratios at 16 substeps. Each calculation restarts from
the same input for every power of two from 1 to 512. The first
successful TR-BDF2 subdivision and the relative change from 256 to
512 substeps are shown below. Each change uses the finer denominator.

| Step, shell | First successful count | Species | TR-BDF2 | Backward Euler |
|---|---:|---|---:|---:|
| 234, 1 | 2 | electrons | 7.59 × 10⁻⁶ | 2.44 × 10⁻³ |
| 238, 27 | 2 | electrons | 3.04 × 10⁻⁶ | 1.00 × 10⁻³ |
| 242, 22 | 16 | He⁺ | 5.42 × 10⁻⁶ | 2.61 × 10⁻³ |
| 246, 22 | 256 | He²⁺ | 7.57 × 10⁻¹³ | 2.30 × 10⁻¹³ |
| 281, 23 | 2 | He²⁺ | 4.09 × 10⁻⁶ | 6.21 × 10⁻³ |

At 246, shell 22, the 512-step He²⁺ density is only 2.17 × 10⁻⁹⁷
per H nucleus. At 242, shell 22, the corresponding density is
5.01 × 10⁻⁸³ and the 256-to-512 TR-BDF2 difference is still 1.38%.
These are trace abundances. The finest calculation still has time
discretization error. Relative changes at 512 versus 256 and
between methods at 512 can differ considerably. The `cross_` columns
use the same number of substeps with TR-BDF2 in the denominator.
Empty fields indicate missing comparisons, including rejected steps.

Retain the two-stage method for temporally resolved chemistry.
Backward Euler is useful for diagnosing a failed step. The coarse
results do not justify accepting it automatically. Test local
resolution of the initial transient and measure its effects on energy,
pressure and reaction rates before changing hydrodynamic timesteps.

## Reproduction

Use Julia 1.12.6 and the molecular-inventory checkout at `5ee7526e`
as IV. Set a to the [assembled series](../../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/ions/README.md#reproduction).
From the verification checkout, use fresh output paths.

```bash
bash test/verify_ion_refine.sh "$OUT/recorded"
bash test/verify_ion_refine.sh "$OUT/recomputed" "$IV" "$a"
```

The first command checks the [archive](trials.tar.gz) against the
[original local calculations](../README.md) and recomputes the two
summary tables. It writes individual comparisons and charge supply
ratios to the results directory. The second command additionally
regenerates all stage tables from native cloud states and requires
byte equality. Both check original-scale backward errors, independent
flux sums, positivity and the signed history reconstruction. The
local tests use one Julia thread and one BLAS thread. No production
solver or radiation input changed.
