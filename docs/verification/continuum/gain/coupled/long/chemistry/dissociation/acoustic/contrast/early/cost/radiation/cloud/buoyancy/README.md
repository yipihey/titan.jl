# Run 36 and the heat source in shell 84

The run later [stalls numerically](stall/) with 376 identical accepted
states. The analysis below addresses the earlier physical failure.

Run 36 is a failed physical consistency test. The [first 69 steps](history/)
of solver `5f07fbdb853a6bb066cceea646afd9d338e7360a` use the same
configuration, boundary and package manifest as [Run 34](../combined/).
The [ambient pressure experiment](../donor/buoyancy/) uses gas pressure
plus the evolved radial radiation stress for the gradient that drives
convection. It retains equilibrium radiation in the derivatives for a
moving parcel. This distinction is present in v1. No state was altered
or used to initialize another calculation.

## Which shells are exchanging energy?

The [flux decomposition and feedback probes](drivers/) separate the
ambient pressure, radiation enthalpy and chemical response.

Number shells from one. The first positive radius bounds shell one.
Face 83 at 1.08524e18 cm separates shells 83 and 84. Convective power
flows outward through this face. Face 84 carries zero convective power
during the measured interval. Temperatures come from checkpoints.
[Heating rates](check.csv) are endpoint values per gram of shell 84.
Positive rates heat the gas. The fraction is the share of all positive
H₂ shell losses, excluding shells heated by the line field.

| Step | T₈₄ (K) | Convection (erg/g/s) | H₂ (erg/g/s) | Cooling share |
|---:|---:|---:|---:|---:|
| 20 | 188.17 | 0.1293 | −0.0001354 | 0.47% |
| 43 | 316.17 | 2.064 | −0.0009675 | 3.29% |
| 55 | 1039.65 | 250.4 | −0.0575 | 66.90% |
| 62 | 2106.26 | 4027 | −1.263 | 97.80% |
| 69 | 4187.07 | 58412 | −12.24 | 99.77% |

Shell 84 becomes the largest H₂ cooling source at step 50 and the
hottest shell at step 54. At step 69, after 1370.42 yr, the central
gas is still at 174.81 K. Shells 83 and 85 are at 23.06 and 177.97 K.
The [power](faces.csv) entering shell 84 is 1.085e39 erg/s. The same
face removes that power from shell 83. At this endpoint the actual
[gas energy rate](energy.csv) in shell 84 including all terms is
58399.5 erg/g/s. The H₂ term opposes the heating. Its rapid increase
alone gives no evidence of a line-solver failure.

## A density inversion in the initial data

The [initialization audit](initial/) checks the paper's gas and dark
matter profiles against the saved states and signed accelerations.

The [initial shell averages](initial.csv) put 49.46% denser gas
outside face 83 than inside it. This feature is present before the
first solver step. The z = 19 initialization uses differences of
enclosed masses interpolated from panel B of ABN02 Figure 2.
Between 0.371 and 0.455 pc that curve rises faster than r³.
The [smooth grid](smooth.csv) also has a rise, 28.77% from shell
82 to 83. Smoothing radial widths alone preserves the input feature.

Integrating the number density in panel A on the same two meshes
instead gives decreases of 7.86% and 6.56% across those interfaces.
Each integral splits at all density knots, using power laws between
them and a constant density to the origin. The ratios are independent
of the particle mass. Using the nominal conversion 1.22 m_H gives
5140.79 solar masses at 22.55 pc on both grids, compared with 5658.45
from panel B. Keep these alternatives distinct. The two reconstructions
also differ in the core normalization, outer mass and gravitational
potential. Only panel B was evolved here.

## Why the result fails a physical check

At every accepted endpoint examined here the implied linear fractional
density deficit of a parcel rising across face 83 exceeds unity. It
is 1.217 at step 1 and 1.058 at step 69. Extrapolating that first-order
estimate to a parcel density would give a negative value. Both gas
densities are positive. The inferred eddy optical depth at that face
is 7.30e−7 at step 69. In shell 84, aT⁴ exceeds the evolved radiation
energy density by a factor of 3.48e7. Treating thermal radiation as
trapped in an optically thin moving parcel requires further physical
justification. This trial does not establish the cause of the late
central heating in the other runs.

The [two-face replay](faces.csv) keeps the states, speed and geometry
fixed. Changing just the frequency to v1's shared buoyancy frequency
changes the power on face 83 by less than 0.62% across all 69 snapshots.
This uses the v1 frequency formula from `buoy_blob` in
`archive/julia/TitanResidFast.jl` with current gravity, uncapped
pressure scale height and frozen-composition expansion coefficients.
The remaining discretization and the chemical network are v2.

Omitting explicit equilibrium radiation terms from the response at
fixed original frequency instead gives −0.805 erg/g/s in shell 84
at step 69. The material response alone has a negative in-phase heat
capacity in that shell for steps 1–61. It cannot be adopted on the
basis of this sensitivity test. No switch, cap or substitute heat
flux has been introduced.

## Independent checks and units

For each of three shells the [response replay](response.csv) solves
at fixed pressure with a unit log-temperature perturbation. The
unknowns are log-density, log-temperature and species amplitudes.
Solve the linearized rate equations simultaneously with the pressure
constraint in 256-bit complex arithmetic. Evaluate dh = de − P dlnρ/ρ
and take real parts after solving. This uses the original local
Jacobians. It checks elimination and rounding. It inherits the solver’s rate data.
Across 207 samples the maximum relative difference from the solver
is 9.22e−13 for heat capacity and 6.68e−13 for expansion. Including
the material-only sensitivity both errors stay below 1.46e−12.
Analytic tests cover a monatomic gas, equilibrium radiation and a
species with finite relaxation time.

All records use cgs units. Energy density is in erg/cm³, pressure
in dyn/cm², angular frequency in s⁻¹, specific heat in erg/g/K,
flux in erg/cm²/s, power in erg/s and acceleration in cm/s².
The H₂ loss uses the exported Float32 net gas loss times exact
checkpoint volume. Shell power is signed and can exceed the net
whole-cloud loss when other shells absorb. These endpoint rates
are not quadrature integrals over the accepted steps.

The Explorer H₂ plots and profile CSV include signed shell power
and positive cooling share. Time histories report the largest
contributor, its power and its share. These can follow different
shells. The Explorer assumes a spherical grid beginning at zero and
uses Float32 log radii. Missing data or unresolved widths invalidate
the global fractions. The mobile comparison bounded the effect of
radius rounding on 1300 samples in Runs 34, 36 and 37. The largest
relative power error was 6.93e−6 or less.

## Reproduce

Use the analysis checkout, SOLVER at 5f07fbd and Julia 1.12.6.
RUN is the original Run 36, HERE is this directory and OUT is
a fresh directory. URL selects Run 36. The Explorer test uses
Playwright at 375 CSS pixels. The independent checker verifies
both face powers against the adjacent exported shell values.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_THREADS=1
python3 -B scripts/cloud_prefix.py --at-least "$RUN" 69 "$HERE/history"
python3 -B scripts/abn02_density.py --mesh "$RUN" | cmp - "$HERE/initial.csv"
julia --compiled-modules=existing --startup-file=no -O0 -t1 --project="$SOLVER" test/check_cloud_shell.jl
julia --compiled-modules=existing --startup-file=no -O0 -t1 --project="$SOLVER" \
  scripts/cloud_shell.jl "$RUN" "$HERE/history/prefix.sha256" "$OUT" 1 69 84
python3 -B test/check_cloud_shell.py "$RUN" "$OUT" 1 69 84 > "$OUT/check.csv"
for f in energy faces response check; do cmp "$OUT/$f.csv" "$HERE/$f.csv"; done
python3 -B test/check_cloud_shell.py --profiles "$RUN" 1 20 50 54 62 66 > "$OUT/profiles.csv"
node test/explorer_cooling.cjs "$URL" "$OUT/profiles.csv"
```

## Identifying this replay on a phone

The explorer marks this failed experiment in its menu and above the
controls using the SHA-256 of provenance.json in [the saved index](stall/prefix.sha256).
The review is separate from the recorded process exit reason. Moving
the run in the list preserves the review. A different run with the
same solver revision does not inherit it.

On the H₂ cooling fraction chart, the button gives the current run, step
and peak across all shells in the primary profile, including shells outside
the zoom. Tap it to select that shell in the probe. A selected shell stays
at that index as time changes. The peak is recomputed for each profile.
At step 512 the positive cooling fraction in zone 1 is 3.35e−32 and
zone 84 accounts for 99.86%. These are simultaneous measurements.
