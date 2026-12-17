# Timing H₂ transfer on the same cloud states

The [local population study](start/README.md) tests nine later profiles
and a full Run 97 step, including the effects on the gas solve and
the independent explorer reconstruction.

For a later test including full hydrodynamic steps, see the
[Run 63 ray comparison](../../z19-ion-secant/ray-support/README.md).

These are operator replays. The running simulations use their original
solvers. Here each measurement is a complete solve from LTE, including
statistical equilibrium, the iterations of the formal solution and the
final diagnostic sweep. Input preparation and the surrounding Newton
solve are outside the measured time.

## Fixed inputs

Use Run 37 step 0 and Run 34 steps 242 and 320. These are three
frozen states on two grids. The previous solver is
`8e853c37aa19cb5e4773d545780da1e048663e62`. Both solvers use
the same temperature, radii, velocity, collider densities, spectral
continuum, CMB and verified molecular tables. The models have 63 levels
and 231 transitions. Keep all 100 rays and the full velocity grids.
Use the coupled solver's population tolerance of 1e−12.

The [comparison](../../../../scripts/compare_h2_sweeps.jl) loads
the reference H2Lines module from the trusted solver checkout alongside
the candidate. Both use the same unchanged H2Levels module. After
one warm pair, alternate which implementation goes first for four
measured pairs per state. Require identical convergence status, iteration
count, maximum change, grid sizes and all bits of nine output arrays
on every call. Also require each reference population to match its
archived value. Store hashes of the checkpoints and the unrounded
arrays. The output checks cover level populations, mean intensity,
diagonal operator, effective escape and incident terms, net line power,
collisional energy exchange, continuum absorption and every face luminosity.

## Small optical depths

In `a5c67c2`, a segment with a signed optical depth of magnitude at most
2⁻⁵⁴ has exactly the same three Float64 weights as at zero. This follows
from round-to-nearest in the existing thin series. The last correction
to 1/2 is less than 2⁻⁵⁶. The corrections to the mean and final
transmission are at most 2⁻⁵⁵ and 2⁻⁵⁴, respectively. The latter can
land exactly halfway to the lower neighbour of 1, which rounds to 1.
With both total and continuum depth in this interval the two
corrections to the coefficient −1/6 in the divided difference are also
smaller than half its spacing. The final multiplication by line depth
is retained. Absorption, stimulated emission and spontaneous emission
still use the actual inputs, including negative and subnormal values.

[Paired times](weights.csv) and [field hashes](fields.csv) give median
times of 1.660 → 1.327, 1.792 → 1.656 and 3.001 → 2.707 seconds.
The setup used Julia 1.12.6, Apple M1, one thread and one BLAS thread
with other calculations sharing the laptop. The first harness attempt
stopped at module loading before any timing. The driver calls the
comparison after loading the reference definitions.

## Velocity grid and continuum

The solver constructs a single sorted velocity grid per transfer. Along
a ray the local Gaussian has contiguous support, shared by all lines
in velocity units. Locate the first and last nonzero profile values
once per shell and ray direction. Outside this range propagate the
continuum, including the incoming line excess from other shells. The
algorithm handles a completely empty interval and preserves the
summation order for excess absorption and luminosity. Both the
existing six-width profile support and the quadrature are unchanged.

Generate separate inner loops for iterative intensity sweeps and for
the final sweep that also measures energy transport. A first trial
passed a runtime Boolean into a Julia value type and allocated an
extra 294400 bytes per solve. Using literal tags gives the compiler
the choice explicitly.

## Combined result

Use the [final paired measurements](timings.csv) to compare both
changes together with the original solver. All twelve pairs gave
the same nine arrays, three population iterations and equal allocated
bytes within each pair. The [intermediate measurements](dispatch.csv)
record the extra allocation before specializing the call sites.
Use within-process comparisons because even the baseline timings vary
across sessions. Times below are medians. The last column gives the
range of original time divided by revised time across pairs.

| State | Velocity bins | Original (s) | Revised (s) | Paired speedup |
|---|---:|---:|---:|---:|
| Run 37 initial | 59 | 1.487 | 1.004 | 1.46–1.51 |
| Run 34 step 242 | 55 | 1.660 | 1.443 | 1.11–1.20 |
| Run 34 step 320 | 155 | 2.820 | 1.708 | 1.60–1.68 |

## Reproduction

Set BASE to the previous clean solver checkout, TABLES to the v1 data
root and SMOOTH and CONTROL to the two archived run directories. OUT
must be a fresh directory. Run from the candidate checkout using
the original Julia manifest.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
bin/titan test h2
julia --compiled-modules=existing -O2 -t1 --startup-file=no --project=. \
  scripts/compare_h2_sweeps.jl "$BASE" "$TABLES" "$OUT" 4 \
  "$SMOOTH" 0 "$CONTROL" 242 "$CONTROL" 320
cmp "$OUT/fields.csv" docs/verification/h2/sweep/fields.csv
```

Timing varies with system load. The comparison checks reproducibility
against the existing discretization. It cannot establish the physical
accuracy of the discretization or the speed of a full collapse.

The [profile comparison](profile/README.md) tests the next change on
three cloud states with collision-induced continuum absorption.
