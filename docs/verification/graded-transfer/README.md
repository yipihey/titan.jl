# H₂ transport on a fixed collapse profile

How sensitive is the 101-shell solution to the formal transfer grid?
We replayed Run 106 at the first crossings of 10⁶, 10¹² and 10¹⁵
hydrogen nuclei cm⁻³ (steps 166, 353 and 438). The original
[graded comparison](../graded-start/README.md) changed only the inner
36 shells. Here every shell participates.

See the [coupled step profile](profile/README.md) for the cost of these
sweeps and the separate question of what limits the physical timestep.
The [line iteration comparison](options/README.md) tests two ways to
reduce repeated solves at fixed physical time.

## Results

The [two-axis study](grid/README.md) at 10¹³ hydrogen nuclei/cm³
varies angular resolution at each radial subdivision.

All three production replays reproduced the stored populations bit for
bit. Across 21 transfers the largest absolute energy gap was below
6.49e−14. Substantially different solutions can meet this check.

| Step | Central density milestone (cm⁻³) | Four annuli per shell | Four radial pieces | Equal 404-ray difference |
|---:|---:|---:|---:|---:|
| 166 | 10⁶ | −6.16e−9 | −5.47e−9 | +6.87e−10 |
| 353 | 10¹² | −0.3253% | −0.0882% | +0.2379% |
| 438 | 10¹⁵ | −0.3246% | +0.1620% | +0.4882% |

The two middle result columns give fractional changes in escaping power
relative to production. The last column compares the two refinements
directly. The largest local differences were in shells 54 and 52 at
steps 353 and 438. Doubling frequency sampling changed escaping power
by at most 2.09e−11 in fractional terms over these three states.

At step 438 using two radial pieces and two annuli per piece changed
the surface power by only +0.00264%, while the shell L1 change was
0.0596%. Opposing changes can cancel. The 404-ray spread exceeds the
202-ray spread in both dense states. These are sensitivities to
different discretizations. They cannot establish convergence, a bound
on the true solution, or accuracy after thermal feedback. Further tests
should vary angular resolution at fixed radial subdivision and compare
evolved profiles on grids that also refine the emitting envelope.

## Method

Use source 471c4992, the original H₂ and collision-induced absorption
tables, the incident CMB and the checkpoint velocity field. Each run
starts the population iteration from LTE at tolerance 10⁻¹². The
production case must reproduce the saved populations bit for bit
before any variants run. No test changes the gas or makes a restart.

In the [trial summaries](transfer.csv), n is the number of equal radial
pieces per original shell, a is the number of equal projected area
annuli per piece, and f sets samples per narrowest thermal width.
Production uses (1,1,2). Subdivision preserves cell temperatures,
collider densities and spectral continuum coefficients. Face velocities
vary linearly inside each original cell. Each piece solves for its own
line populations. Splitting a cell also changes the tangent rays and
the Doppler shifts integrated along them.

[Shell powers](shells.csv) sum the volume integral of line emission
minus continuum absorption back onto each original shell in erg/s.
The signed `gap` compares their sum with the escaping luminosity,
normalized by the sum of absolute shell powers. The column `shift`
is the change in escaping luminosity relative to the production case.
`L1` divides summed absolute shell power differences by the production
sum of absolute shell powers. `peak_shell` is the original shell with
the largest absolute change and has no meaning for identical profiles.

The [equal ray count comparison](equal.csv) compares (1,m,2) with
(m,1,2) for m = 2 and 4. Differences use the first case as reference.
This controls the ray count and frequency bins. Ray positions, chord
lengths and population sampling still differ.

## Reproduction

Use a clean checkout of the solver revision as SOURCE, the directory
containing H2lines and continuum data as TABLES, the managed Run 106
directory as F and a fresh output path as OUT. Launch from the audit
checkout with Julia 1.12.6.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --startup-file=no --project="$SOURCE" --compiled-modules=existing \
  scripts/graded_transfer.jl "$TABLES" "$F" "$OUT" 438 353 166
python3 scripts/check_graded_transfer.py "$OUT" > "$OUT/equal.csv"
python3 test/test_graded_transfer.py
```
