# Upstream timestep weights at 8439758d

**Keep the existing audit controller for now.** The upstream change
can move the same manufactured local error across the TR-BDF2
acceptance limit of 1.2. The tests call the actual error estimator.
They isolate one component of curvature without solving a gas step.
They do not establish the frequency of these conditions in a star.

| Probe | [8439758d](collar8439758d.csv) | [Audit 303c8678](collar303c8678.csv) |
|---|---:|---:|
| Ionization in one shell | 0.28752 | 14.376 |
| Same gas in two or four shells | 14.376 | 14.376 |
| Radiation at zero flux, one shell | 0.0010803 | 16.233 |
| Radiation at flux 1e−18, one shell | 16.233 | 16.233 |
| Radiation at flux 100, one shell | 0.0010803 | 10.803 |
| Radiation at flux 100, four shells | 0.00027009 | 10.803 |

## Ionization

The first exterior shell spans 3–4 × 10¹³ cm, with uniform density
1.5e−13 g/cm³ and temperature 5000 K. The estimator sees x(H⁺) move
from 0.1 through 0.2 to 0.8. Its weight drops to 0.02 because the gas
has nonpositive face velocities and a column of at least 1 g/cm².
The exemption for a jump from below 0.50 to above 0.99 misses this
transition. Subdivision halves the per-cell column and removes the
discount. Both zero and −1000 km/s produce these results. The example
isolates partial ionization in the collar. It does not test the
separate single-cell bleaching rule or identify a front speed.

## Radiation

In a separate cold test, the total radiation energy density is
1e−6 erg/cm³ and one group doubles at the intermediate stage only.
Fluxes are in erg/cm²/s. For positive flux magnitude the memory
weight tends to one as flux vanishes. At exactly zero 8439758d
instead uses the thermal fraction multiplied by a column of 1e−4
in cgs. The discontinuity occurs without transport across a face.
At finite flux both new terms can decrease linearly with shell width.
Mass column alone does not measure group absorption optical depth.

Preserve the continuous zero-flux limit and track ionization errors
through the entire transition. Before accepting relaxed weights,
compare front position, ionized mass, photon balance and emergent
luminosity at matched times on refined meshes. Discounting the
estimator after a solve cannot directly repair a failed Newton solve.

## Reproduce

Use Julia 1.12.6 and the same resolved dependencies for both projects.
SOURCE is a clean checkout of each listed solver revision. Run this
from the checkout containing the probe.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --startup-file=no --compiled-modules=existing --project="$SOURCE" test/audit_collar.jl
julia --startup-file=no --compiled-modules=existing --project=. test/test_surface_weights.jl
```
