# Pressure response at the first interior face

The [thermal test](../README.md) found an unusually large sensitivity
to the temperature of shell 2 at pilot step 373. Here we solve for
the density of a parcel subject to a prescribed pressure change.
The calculation isolates an error in how the code converts pressure
changes into density changes. It also tests whether correcting that
error removes the large inward flux.

## Two ways to solve the same equations

Write Γ for the complex ratio of a parcel's logarithmic pressure
perturbation to its logarithmic density perturbation. The first-law
trial 341bbab computes Γ separately in the two zones at their local
turnover frequencies. It keeps the real part of each and averages
the two before dividing the pressure jump by the result. This
projection order was also used in v1, for example in buoy_blob
in julia/TitanResidFast.jl at 6e912d8. The historical frequency and
other parts of the convection calculation differ.

For a mean response Γ = a + ib and a real logarithmic pressure
jump p, the solution of Γ x = p has real part p a/(a²+b²).
Dividing by the real part first instead gives p/a. When b is
nonzero, this expression has a pole at a = 0 even though the
complex linear equation has a unique finite solution. Trial
98a9f31 keeps the same arithmetic mean, divides by the complex
response and then projects. It retains the real division when
the response is real. A zero complex response remains undefined.
No lower bound on a, cap on flux or change of opacity was introduced.

The independent calculation in scripts/cloud_phase.jl sets p = 1
in each zone and solves the simultaneous equations for log density,
log temperature and all species perturbations. It uses the equation
of state and chemical rate derivatives from Titan. For frequency ω,
pressure P, specific internal energy e and abundance sources S,
the equations are

    dP = P
    de = P dρ / ρ²
    i ω dx = dS

The pressure and energy include the same equilibrium radiation
terms as the existing parcel model. A complex dense solve with
256-bit arithmetic gives the zone compliance dρ/ρ. Its reciprocal
recovers Γ. The comparison then applies the solver's arithmetic
mean and uses the two alternative pressure conversions in the
buoyancy term. The zone derivatives and the heat-flux prefactor
are shared inputs. This checks the linear solve and projection
order, leaving the physical validity of the parcel model open.

## Controlled scan

Hold step 373 fixed except for the temperature of shell 2. Scan
300–426 K in increments of 1 K to span the temperatures at steps
374 and 372. Bisect each detected sign change of the real mean
20 times, giving a final bracket just under 10⁻⁶ K. This width
resolves the numerical behavior of the formula. It has no bearing
on the accuracy of the simulated temperature. The test does not
assert that the evolving gas visited these intermediate states.

At both crossings the imaginary part of the mean stays nonzero.
The table uses both sides of the final [original](before/brackets.csv)
and [revised](after/brackets.csv) brackets. Fluxes in erg cm⁻² s⁻¹
are positive outward.

| Shell 2 T (K) | a | b | 341bbab | 98a9f31 |
|---:|---:|---:|---:|---:|
| 368.77307987 | +1.37e−8 | −0.18369 | +1.652e12 | −468805.04 |
| 368.77308083 | −2.44e−8 | −0.18369 | −9.291e11 | −468805.07 |
| 397.81136227 | −6.95e−7 | −8.04716 | −3.225e10 | −474013.71 |
| 397.81136322 | +9.07e−7 | −8.04716 | +2.470e10 | −474013.71 |

On the 127 whole-kelvin samples the largest absolute change in
flux was 2.4755e6 erg cm⁻² s⁻¹ at 369 K. Only one of those 127
fluxes changed sign. See the [before](before/scan.csv) and
[after](after/scan.csv) scans. A coarse sign count misses the
unbounded behavior at the two crossings.

## What the saved states show

None of the 68 first-face fluxes changed sign between the
[previous](before/history.csv) and [revised](after/history.csv)
calculations. The largest absolute change was 926.35 erg cm⁻² s⁻¹
at step 373, from −417397.34 to −418323.70. At 377 the revised
flux is still −600550.58. Removing the two poles leaves the large
inward flux in place. These are recalculations at the original
pilot states. Neither trial generated the pilot trajectory.

The [six-shell response](peak.csv) of the revised operator still
has a local maximum at step 373. The gas rates at steps 372, 373
and 374 are 0.793, 8.764 and 0.311 s⁻¹ respectively. Halving the
temperature increment changes the middle value by less than 0.001%.
The [matched first-law replay](../README.md#first-law-parcel-response)
gives 9.766 s⁻¹ at step 373 before changing the projection.

## Numerical checks

The [comparison](validation.txt) checks 68 endpoints, 127 scan
points and 80 bracket records. Every entry except the flux agrees
exactly between the two runs. Across all three sets the largest
absolute discrepancy between the revised flux and the independent
pressure calculation is 1.63e−9 erg cm⁻² s⁻¹. In the comparison
script the tolerance scales with the peak absolute flux of each
set. The allowance covers 64 units of Float64 roundoff for the
face arithmetic plus twice the measured error in the response.
This is an assembly check. It sets no physical accuracy criterion.

The gamma_error column compares the real parts of Γ with the
production elimination in the two zones, normalized by the larger
complex magnitude. The nad_error column uses the absolute difference
in the real logarithmic temperature response. The backward column
gives the maximum absolute residual of the simultaneous equations
divided row by row by the sum of absolute terms including the
right-hand side. All are dimensionless. omega is the angular
frequency of shell 2 in s⁻¹. inverse_real and real_inverse report
1/a and a/(a²+b²). reconstructed is the original projection.
pressure_flux is the independent prediction for the new projection.

Both revisions passed all 37 analytical checks for a parcel with
one delayed excitation. The solver trial passed 392 smoke checks,
including 32 tests of the pressure response and its derivatives.
The independent derivative suite passed 122 checks of the
second-order lift and eight checks of identical residual values.
The managed workflow passed 17 continuation checks and 14 time and
error-bound checks. Integration passed 746 explorer checks and 32
signed H₂ chemistry checks. The solver suite passed 12,309 checks and
the separate production suite passed 341, including the
[active convection restart](../../restart/README.md). Exclude elapsed
test times from performance comparisons because validation jobs were
paused during other diagnostics.

The [driver check](driver.csv) advanced a fresh 12-zone Eulerian cloud
to 5e6 s in two TR-BDF2 steps with analytic cooling, without rejection.
This checks the driver with the complex response. It supplies no
independent cloud trajectory with coupled spectral transfer.

Repeat in an instantiated 98a9f31 checkout with Julia 1.12.6,
`--compiled-modules=existing -O0 -t1` on the launcher path, one BLAS
thread and a fresh CHECK directory.

```sh
set -e
julia --project=. --startup-file=no test/test_lresp_exact_second_order.jl
for tier in smoke workflow integration solver production; do
    bin/titan test "$tier"
done
bin/titan run eulerian --out "$CHECK" --nz 12 --steps 2
bin/titan status "$CHECK"
```

## Reproduction

Use the analysis scripts at 3436e29 and the checker alongside this
report, Julia 1.12.6, Python 3.11+ and the original z = 19 RUN.
BEFORE and AFTER are instantiated solver checkouts at 341bbab
and 98a9f31. Set HERE to this directory and OUT to a fresh path.
The probe verifies the checkpoint and input digests before use.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_THREADS=1
mkdir "$OUT"
manifest="$HERE/../../../../../prefix.sha256"
for label in before after; do
  solver="$BEFORE"
  if [ "$label" = after ]; then solver="$AFTER"; fi
  julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$solver" \
    -e 'include("test/test_cloud_phase.jl"); phase_history(ARGS...)' \
    "$RUN" "$manifest" "$OUT/$label"
  for f in history scan brackets; do cmp "$OUT/$label/$f.csv" "$HERE/$label/$f.csv"; done
done
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$AFTER" \
  scripts/cloud_thermal.jl "$RUN" "$manifest" "$OUT/peak" 371 375 6
cmp "$OUT/peak/thermal.csv" "$HERE/peak.csv"
python3 -B test/check_cloud_phase.py "$OUT/before" "$OUT/after" > "$OUT/validation.txt"
cmp "$OUT/validation.txt" "$HERE/validation.txt"
```
