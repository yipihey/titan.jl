# When weak LW radiation slows the z = 19 cloud

The [timestep and surface flux study](refine/README.md) repeats this
experiment through 21,745 years with finer output intervals and checks
the separate contribution of the outer IR flux to retries.

The [dense remap tests](../../primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/mesh/work/wave/reconstruction/motion/README.md)
found no Newton correction where the Lyman–Werner (LW) energy
equation failed alone. The original dilute cloud does have such
corrections. Use the existing guarded LW test as an opt-in experiment
here. A global change in radiation accuracy is unwarranted.

[Matched steps](results/summary.csv) · [Endpoint differences](results/differences.csv)
· [Illumination test](results/pulse.csv) · [Retry ledger](results/retries.csv)
· [Strict trajectory](results/strict.csv) · [Guarded trajectory](results/guarded.csv)
· [Local error checks](results/limits.csv)

## What was varied

Start from the [Run 63 input](../../z19-ion-secant/README.md) before
any evolution. This is the blue ABN02 profile at z = 19. Twelve outer
faces of original shells 75–86 have positive radial velocity. The red
profile is a later comparison. The 100 shells include all gas to the
origin. Use the same static halo, source tables and initial radiation
energy and flux in each of six groups, with the 54.5 K background.

The source stores H⁺ and H₂ but lacks H⁻ and H₂⁺. In the balanced
initialization solve the existing conditional steady rate equations
at fixed temperature, H⁺, H₂, helium, deuterium and continuum. Account
for H⁻ and twice H₂⁺ in the H inventory and their opposite signs in
charge. Recompute free H, electrons, columns, gas energy and pressure.
This is an initial condition only. Both ions evolve at finite rates
afterward. The [independent rate check](../../../../test/test_ion_origin.jl)
reassembles individual forward and reverse products in 256-bit arithmetic
using the same rate coefficients. In 100 shells the maximum relative
imbalances were 2.29 × 10⁻¹⁶ and 1.96 × 10⁻¹⁶. The alternative zero-ion
start changed the H₂ fraction by up to 7.42 × 10⁻¹² and temperature
by up to 9.93 × 10⁻⁸ K at the end of the original 2 × 10⁶ s step.

The component solver uses moving mass shells and a prescribed surface
speed. It includes gravity, viscosity, pressure work, six continuum
groups, finite chemistry and a separate H₂ line solve. It uses a
stationary angular closure with moment storage. It omits convection
and turbulence and differs from the Eulerian transient IR calculation.
These trials cannot be appended to Run 69 or treated as the flagship.

## Which test changed

The standard requirement is a scaled residual of at most 10⁻⁸.
For LW energy only, test a ceiling of 10⁻⁶, the configured H₂ coupling
scale. The existing `IonTransport.weak_lw` in solver `e3a5612a` requires
every affected shell to pass all of the following at every line solve.

- Both temperatures are within 10–10,000 K.
- With C converting LW energy density into the unshielded dissociation
  rate, Δt C max(E_old, E_new) × 10⁻⁶ ≤ 10⁻⁸.
- With R the integrated LW balance defect per volume, both Δt C |R|
  and |R| / (n_H k_B T_old) are at most 10⁻⁸.

All other rows, the independent face force, inventory checks, H₂ line
convergence and mechanical change limit remain unchanged. These are
local estimates. A residual need not equal the error after radiation
propagates into another cell.

## Same duration, same initial state

The first accepted strict interval was 9,205,403,354.397497 s (292 yr).
Hold its duration fixed, vary the number of equal backward Euler steps,
and count Newton corrections in all line passes. Exclude the earlier
attempts that determined this interval.

| Substeps | Strict | Guarded | Maximum absolute H₂ fraction difference | Maximum temperature difference |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 31 | 15 | 6.51 × 10⁻¹⁹ | 1.95 × 10⁻⁹ K |
| 2 | 46 | 25 | 6.51 × 10⁻¹⁹ | 2.90 × 10⁻¹⁰ K |
| 4 | Stalled on first substep | 40 | unavailable | unavailable |

The stalled residual was LW energy in the first shell at 1.172 × 10⁻⁸.
The largest other row or force error was 3.76 × 10⁻¹⁴ or less. Under
guarded refinement, the peak H₂ fraction difference decreased from
1.63 × 10⁻¹⁰ to 9.45 × 10⁻¹¹, temperature from 1.58 × 10⁻⁴ to
8.31 × 10⁻⁵ K. The single-step field difference was 3.31 × 10⁻⁷
of peak strict LW energy. H₂ fractions count hydrogen nuclei. Counts
measure nonlinear work. Compilation and per-iteration costs prevent
interpreting them directly as elapsed time.

Add a uniform LW energy of 8.776485060191317 × 10⁻¹² erg/cm³ once,
equivalent to an unshielded exposure of 0.1 over 2 × 10⁶ s if retained.
The exposure check vetoed relaxation. Both calculations took five
corrections, with identical numerical output files and 7.224% loss
of the outermost shell's initial H₂ abundance.

## Adaptive experiments

The strict experiment was stopped during step three. Two verified
steps and their 14 retries are archived. Of the first eight rejections,
three stalled in HD and five ended with LW energy alone above target.
On the second step another three stalled on outer gas plus radiation
energy and three ended on LW. A guard cannot cure every retry.

The guarded experiment ended at 6.862200687678322 × 10¹¹ s, the
rounded time of the earlier cloud's step 30. Two accepted steps used
21 and 30 corrections. All four retries preceded step one. One was
limited by HD and three by the outer energy equation. The two adaptive
experiments have different targets, hence different first proposals.
Use the fixed durations above for cost comparisons. Two steps provide
insufficient time resolution to establish the cloud trajectory.

In the limits table each row represents a relaxed LW balance in a
single shell and line pass. Summing only the final passes of accepted
steps at each mass, the largest accumulated residual exposure was
9.52 × 10⁻⁹ or less and the thermal ratio below 7.45 × 10⁻¹⁴. The
guard enforces a per-pass test. The sums include estimates only for
rows where the ordinary test failed. Long integrations still need cumulative
error controls and a comparison of transported radiation through a
rising source. In the summary table the three error sums include
discarded line passes for a deliberately conservative comparison.
The H₂ forward loss uses final-field shielding in each accepted step.

## Reproduction

Use Python 3.11 or later and h5dump. Use the verification checkout
containing this report and fresh output directories. The first command
checks the [archive](startup.tar.xz) and independently rebuilds the
tables from the original native input and solver outputs. The second
also extracts solver `e3a5612a` from the indicated Git repository,
uses the pinned manifest, reconstructs the initial gas and repeats
the second guarded half step from a cold checkpoint. Supply the same
H₂ and CIA tables as for Run 63.

```sh
bash test/verify_ion_origin.sh "$OUT"
bash test/verify_ion_origin.sh "$COLD" "$IV" "$TABLES"
```

For fresh experiments, set the one-thread environment from the script
and use its solver checkout. Each command creates a separate history.

```sh
j=(julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$COLD/solver")
args=("$COLD/initial" "$TABLES")
mkdir "$NEW"
"${j[@]}" test/test_ion_origin.jl "${args[@]}" "$NEW/balance"
"${j[@]}" test/ion_origin.jl "${args[@]}" "$NEW/first"
"${j[@]}" test/ion_origin_lw.jl "${args[@]}" "$NEW/weak"
"${j[@]}" test/ion_origin_pair.jl "${args[@]}" "$NEW/pairs"
"${j[@]}" test/ion_origin_guarded.jl "${args[@]}" "$NEW/guard" 6.862200687678322e11
"${j[@]}" test/ion_origin.jl "${args[@]}" "$NEW/free" 1.258507825550919e13
```

The final command may continue beyond the archived prefix. Both
adaptive commands accept an optional final checkpoint directory.
The guarded and strict restart contracts are distinct.
