# H₂ line cooling with a six-group continuum

The [moving-shell follow-up](moving/README.md) tests the LW allowance
and reuses the coupled solution between H₂ line updates.

[Open the shell replay](results/replay.html) · [Matched controls](results/comparisons.csv) ·
[Energy and solver records](results/steps.csv) · [Precision tests](results/levels.csv)

**The line and continuum calculations agree on the energy budget when
the excess line luminosity is counted once.** In all 42 accepted
substeps the largest positive H₂ shell power occurs in shell 53 near
1,106 K. In the three single-step tests this shell supplies about 10.72%
of the net escaping H₂ luminosity. The largest temperature response is
in shell 49. The escaping H₂ power is about 1.618 × 10³⁶ erg/s, or
5.23–5.27 times the net continuum luminosity at the outer boundary.

These tests isolate transport, finite primordial chemistry and thermal
feedback at fixed radius and density on the 100-shell Run 69 mesh.
Each starting snapshot is independent. The gas is at rest, the angular
continuum closure is stationary, and H⁻ and H₂⁺ start with zero stored
populations. Radiation energy, the thick flux equation and the material
state retain time storage. Motion, pressure work, gravity, convection
and nuclear burning are absent. The original Run 69 calculation and
production solver are unchanged.

## What changes when the H₂ lines are included?

| Starting step | Elapsed seconds | Temperature change in shell 49 (K) | Maximum absolute H₂ fraction change | Shell |
|---|---:|---:|---:|---:|
| 254 | 56,565.60 | −0.146409 | 3.378 × 10⁻⁶ | 39 |
| 260 | 28,858.66 | −0.074704 | 1.656 × 10⁻⁶ | 38 |
| 292 | 2,305.38 | −0.005968 | 1.075 × 10⁻⁷ | 37 |

Compare each single-step solve with a continuum-only solve on the same
mesh, with the same duration and numerical policy. The H₂ fraction
counts hydrogen nuclei in H₂. Two versus four substeps changed this
fraction by up to 8.56 × 10⁻⁷, 5.46 × 10⁻⁷ and 7.39 × 10⁻⁸ respectively
at common clocks. The effect on abundance at the hot start remains
comparable to the timestep uncertainty. The relative change of
integrated H₂ escape under that refinement was below 3.42 × 10⁻⁶.
Angular, spatial and line frequency convergence are still open.

The [guarded LW allowance](../README.md) saved no Newton iterations
in these comparisons once the final radiation correction below was
available. Each policy used 385 corrections in total over the three
starts and 1, 2 and 4 substeps. The largest differences over all common
clocks were below 1.37 × 10⁻¹² K and 3.34 × 10⁻¹⁶ in H₂ fraction.
The count excludes local scalar evaluations and cannot establish equal
runtime. Keep the strict LW check in this formulation.

## Accounting for absorption and escape

The continuum includes collision-induced absorption (CIA), HD and
atomic emission. Analytic H₂ line cooling in the IR group is off because
the separate spectrum supplies it. For the line calculation use the
same opacity routine, sampling the background before band-averaged
CIA is added. Titan adds monochromatic CIA at each line frequency.
The formal sweep subtracts the line-free solution, including the
radiation incident from the 54.5 K background. The net excess absorbed
by the continuum has already been removed from the escaping line
power.

For each trial solve the six continuum groups and material together.
Hold the signed difference of outer and inner H₂ luminosities in each
shell fixed during that solve. Its time integral enters total energy
exactly once. Recompute the 63 level populations and 231 transitions,
then compare the new powers with the held values. Start with zero
power for the first substep. Carry the last refreshed powers into
later substeps. The first pass at the initial clock reproduces the
continuum-only Newton history exactly.

Require the native population and ortho-fraction change below 10⁻¹².
The sum of absolute changes in shell power divided by the sum of
absolute refreshed powers must be at most 10⁻⁶. Also check every
energy change against (5/3) P V, using the same tolerance and thermal
scale as the earlier moving-shell test. The line-power closure test
compares each signed face difference with volume times line emission
minus excess continuum absorption. The maximum sum of absolute errors
relative to the sum of absolute powers was 2.51 × 10⁻¹³ over 100 sweeps
of the full transfer calculation, each including its own population
iterations. The discrepancy in gas plus continuum storage and all
boundary losses was below 3.90 × 10⁻⁷ of summed absolute surface
energies using applied line power. With the refreshed surface
luminosity the discrepancy stayed below 6.83 × 10⁻⁷ of H₂ escape.

## Cancellation and the final Newton correction

Reusing a trial with no line losses stalled the next solve in the LW
band in shell 32 at 254 and 260. Restart each outer iteration from the
same physical step input. Direct Newton then stalled near the target
in the optical group in shell 31 at 260. Full undamped small steps
also oscillated across the target in the LW group at 254.

Once the full Newton proposal passes the material and total energy
checks, try scalar bisection for any remaining failing radiation rows.
Hold face powers and exterior columns fixed only for that proposal.
The relative search radius is the square root of the requested
tolerance, so quadratic terms for smooth order-one dependencies are on
the tolerance scale. Skip unbracketed roots. Rebuild the entire field,
opacities and columns, retain an improvement in the search objective
and check every original equation. No correction is applied after
acceptance. Both the controls and the coupled runs use this search.
The older continuum-only experiment retains its original policy.

**A direct sum of collisional heating and cooling is unreliable in
the dense core.** At step 292 the gross rate in shell 1 was
2.52 × 10²¹ erg cm⁻³ s⁻¹. The stored double precision populations
gave −5.47 × 10⁴ by direct subtraction. Re-solving the stationary
level equations at 224 bits gave +5.6042 × 10⁻¹⁰, consistent with
the native radiative emission of +5.6065 × 10⁻¹⁰ before continuum
absorption. The maximum population difference in that shell was only
2.42 × 10⁻¹⁷. Subtracting the similarly sized continuum absorption
makes the local sign of the very small excess especially sensitive.
Use the conservative luminosity difference in the energy equation.

The independent dense solve fixes the final radiation coefficients,
downward collision tables and ortho fraction, imposes normalization,
and recomputes upward rates from detailed balance. At 144 and 224 bits
the radiative rates agree to the saved double precision in 15 probes.
This tests cancellation at a fixed radiation field. It cannot verify
the high-temperature extrapolation of collision data or the angular
solution. Keep the collisional value as a conditioning diagnostic.

## Reproduction

Use Julia 1.12.6, these verification scripts, solver checkout IV at
`4d840114c5e6dea41797652513d00bd1c3b2774f` and the same H₂ and CIA
root as [Run 69](../../../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/turn/mass/transport/coupled/README.md).
Use fresh output directories. The first command checks the archive,
reconstructs both energy budgets and regenerates the replay. The
second also rebuilds all calculations. The browser check needs Node
with Playwright and Chromium.

```bash
bash test/verify_ion_line_transport.sh "$OUT/check"
bash test/verify_ion_line_transport.sh "$OUT/rebuild" "$IV" "$TABLES"
node test/ion_line_replay.cjs "$OUT/check/results"
```

The [archive](trials.tar.xz) contains 18 coupled runs, 18 controls
and the precision records. The coupled batches took 120, 119 and
124 seconds including compilation and output. A single batch of
controls took 80 seconds. The separate precision reruns took 56
seconds. Peak resident memory was below 1.83 GB per process with
one Julia and one BLAS thread each. Runs overlapped on a shared host.
