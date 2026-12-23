# Why peak inflow differs across grids

Use the [same fixed spheres and density interval](../README.md). These
are offline evaluations of archived states. No solver coefficients
or states change. Rates are in M☉ per Julian year, inward positive.

At 0.862703 R☉ the time-averaged inward speed drops 3.7% on refinement
from Run 107 to 108. Reconstructed face density increases 15.5%. The
higher density more than compensates for the slower gas.

| Run | Speed (km/s) | Face density (g/cm³) | Inflow | Reconstructed one grid coarser | Spherical centroids |
|---|---:|---:|---:|---:|---:|
| 106 | 6.467 | 0.001223 | 0.56814 | — | 0.58978 |
| 107 | 7.659 | 0.001351 | 0.74263 | 0.61896 | 0.75164 |
| 108 | 7.375 | 0.001560 | 0.82594 | 0.77254 | 0.82856 |

The [moments](moments.csv) use trapezoidal integration of each quantity
with endpoints interpolated in log density. The velocity and density
columns are in cm/s and g/cm³. Radius is in R☉, dt in seconds. Native
mean inflow agrees with the trapezoid column of the original ledger.
Each run uses its own time weights. Clock central uses the first cell.
Clock common uses the density inside the original first sphere after
volume averaging. The fine minus intermediate difference at the peak
changes from 0.083309 to 0.083259 with this alternative clock.

## Two independent ways of separating the difference

Each [comparison](terms.csv) subtracts the previous run from the named
run. The two decompositions each recover the same total.

* Split the change of the product of time means symmetrically. Multiply
  the change in mean speed by the average of the two mean densities,
  and conversely for density. Multiply both by area and convert units.
  Covariance is the remaining change in the time mean of the product,
  including endpoint interpolation. At the peak, Run 108 minus 107
  gives −0.02971 from speed, +0.11294 from density and +0.00008 residual.
* Combine adjacent shell masses on the finer mesh, keep the common
  face speeds, and repeat graded van Leer reconstruction. The difference
  between native and restricted inflow is 0.05340, or 64% of the gap.
  The remaining 0.02991 compares the evolved profiles on equal spacing.
  This diagnostic includes information lost by averaging. It cannot
  isolate the accumulated effect of the solver's flux discretization.

At 1.117048 R☉ a small change in net inflow hides large opposing terms.
Speed contributes +0.10587 and density −0.11957. As a result the finer
grid increases the mean loss from the intervening shell from 0.17355
to 0.27093 M☉ per year. These short interval means should not be
extrapolated to a stellar accretion history.

## Geometry check

To test the treatment of volume averages, replace arithmetic radial
midpoints only in the offline density reconstruction. Integrating r
against r² dr between a and b gives the centroid
3(a+b)(a²+b²) / [4(a²+ab+b²)]. This reproduces the exact interior
face value for a density linear in radius when the inputs are spherical
volume averages. The test integrates those averages independently by
Simpson quadrature for both flow directions. At the peak the relative
gap becomes 10.2% instead of 11.2%. Changing the centroid alone leaves
most of the discrepancy. An evolved solution would also change the
velocity, chemistry and pressure. This experiment cannot predict the
sign or magnitude of that feedback.

## Reproduce

Use Run 106, 107 and 108 in order with the archived checkpoint hashes
in the parent folder. The output directory must be new.

```sh
data=docs/verification/graded-start/quarter/sonic/inflow
python3 -B scripts/graded_inflow_terms.py "$F" "$J" "$Q" "$data" "$out"
python3 -B -m unittest test.test_graded_inflow_terms test.test_graded_inflow test.test_graded_force_rate test.test_graded_retreat test.test_graded_drain
```
