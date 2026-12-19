# H₂ material response and one implicit stage

This experiment tests the local implicit response and a single backward
Euler stage. No simulation steps were accepted. The ABN02 run command
continues to use analytic H₂ cooling. The three [transfer examples](../iterated/README.md)
on the explorer remain independent snapshots.

## Reproduction

Use Julia 1.12.6 with the [verification environment](../../abn02-manifest.toml),
[external tables](../tables.toml) and fresh output paths. The material
study used revision `710ceb5` and the stage study used `5790700` on arm64
macOS. The scripts share no solver state between processes.

```sh
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
D=runs/h2-material
mkdir -p "$D"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project=. scripts/h2_material_check.jl ../popiii_lit "$D/response" cloud dense bounce
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project=. scripts/h2_material_check.jl ../popiii_lit "$D/continuum" cloud dense bounce --continuum
checks="$PWD/docs/verification/h2/material/SHA256SUMS"
(cd "$D" && shasum -a 256 -c "$checks")
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. scripts/h2_stage_check.jl ../popiii_lit "$D/stage" 12 2e6
```

## Held radiation field

Solve transfer with spin populations to an absolute population change of
1e−12. Hold the effective escape probabilities and incident intensities
fixed during Newton. Recompute the 63 level populations for trial gas
states. With ortho fraction x satisfying x = f(g,x), the derivative of
the local radiative loss Q along a gas direction g is
Q_g + Q_x f_g / (1 − f_x). This needs five gas partials and one spin
partial, independent of the number of Newton directions. Reuse the result
only at exactly equal gas inputs for that shell and field. Continuum
heating is subtracted once, proportional to density at fixed mass opacity
and intensity. The remaining loss goes directly into the thermal equation.
The multigroup infrared equation loses the analytic H₂ exchange.
Other cooling mechanisms stay in place.

The [measurements](material.csv) cover 100 shells per profile with zero
continuum and with extinction ρ κ_P from the IR group. The latter tests a
specific approximation to continuum absorption. Its accuracy across the
line frequencies remains open. The archived v1 local calculation uses
the same held coefficients, so this comparison tests the response alone.
For each zone divide errors by the larger of the absolute net rate and the
largest absolute derivative with respect to ln ρ, ln T and log densities
of H, H₂, He and H⁺. This avoids division by a nearly cancelled rate.

* Across 600 cases the largest scaled v1 difference was 2.88e−14 or less.
  The difference from the original transfer solution was below 3.66e−16.
* The derivative error was below 1.20e−11 against Richardson extrapolation
  of centered differences at h and h/2. A 1e−4 log perturbation balances
  roundoff against fourth order truncation, with temperature restricted
  to half the distance to the nearest interpolation knot.
* The sum of absolute shell power differences from the luminosity
  increments, divided by the sum of absolute line powers before continuum
  return, was below 1.46e−13. Luminosities are in erg/s. The continuum
  depth on the bounce profile was 1.67e9. Agreement here establishes
  discrete accounting only.
* Warm evaluation of 100 local rates took 2.83–3.00 ms with zero measured
  heap allocation and 1,060,464 bytes of reusable scratch. This excludes
  the transfer sweep, derivatives and hydrodynamics.

## Gravity control

The 12-shell initial Eulerian cloud was evaluated with and without the
[compatible gravity work correction](../../gravity/README.md). Each case
uses a separate copy of the same initial guess for each cooling method.
An initial solve at 2e6 s and two further solves with the same old state
measure sensitivity to refreshing the field. They all represent the
same interval. Three evaluations are a diagnostic choice only.

The first Newton solve took five iterations in each case. At the initial
state the sum of the changed gas and IR rows matched the independent line
power to 1.17e−11 in ordinary rows and 3.81e−12 in thermalized rows.
All other rows were identical. After the first solve the sum of absolute
differences between held shell losses and refreshed luminosity increments
was below 9.36e−13 of the sum of absolute increments.

| First solve | [Default gravity](default.csv) | [Compatible gravity](compatible.csv) |
|---|---:|---:|
| Analytic H₂ imbalance (erg) | −6.18750e40 | −7.12419e36 |
| Line H₂ imbalance (erg) | −6.18847e40 | −1.68263e37 |
| Outward line energy (erg) | 5.34546e39 | 5.34546e39 |

Imbalance is the change in total energy plus outward boundary work and
dt times held line power, less internal sources. The raw difference
between the change in binding energy and interior gravity work is
−6.18669e40 erg for both cooling methods. The compatible case includes
the outer potential flux and a thermal correction for interior transport.
The raw gravity difference then ceases to be a separate error term.
The initial discrepancy is present with either cooling method and falls
to 0.315% of line energy or less with the compatible scheme. Do not infer
accuracy at this level. The net radiation change exceeds 1e45 erg and
the total energy difference fluctuates by 2.13e37 erg between repeat
solves. Component changes, sources and work are in erg, powers in erg/s,
central temperature in K and central density in g/cm³. Timing includes
compilation on first use. Peak is process high water memory in bytes.

The synthetic H₂ suite passed 193 assertions. The existing smoke,
workflow, solver and production suites passed 111, 26, 12,309 and 184.
Exact managed continuation covered the analytic baseline. The coupled
method still needs a time integration and restart study, convergence
tests in opaque gas, spectral validation of the continuum treatment and
a tighter budget computed from local energy differences.
