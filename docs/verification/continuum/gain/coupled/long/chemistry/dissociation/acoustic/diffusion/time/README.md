# Time integration of turbulent speeds

The [spatial energy test](../README.md) compares instantaneous
derivatives. A separate issue arises over finite time steps. In
the first TR-BDF2 stage Titan used midpoint speeds for the heat
flux, mixing and parcel frequency, but endpoint speeds for the
buoyancy, drag and transport of turbulence. It also used endpoint
dual mass for the acceleration term. This made an isolated
smooth drag calculation first order in time.

Trial 6a16ebf builds on the paired diffusion stencil c4436d2.
Both stage speeds and stage masses already exist in the coupled
residual. Use them in the spatial terms of the speed row, the local
sources and the energy fluxes. Keep the time differences of M w
and M w², the boundary values, and the nonnegative-speed constraint
on the endpoints. The second stage and backward Euler use the new
state for their sources and transport as before.

## Relaxation with a known solution

In a fixed ideal gas background with uniform pressure and density,
zero flow and no turbulent diffusion, the assembled interior row
gives ℓ dw/dt = −w(w+B). Here ℓ = 1.49994917e10 cm, B = 2Ua =
10,997.7487 cm/s and the starting speed is 30,000 cm/s. At one
initial decay time ℓ/(w₀+B) = 365,861.35 s the exact speed is
13,973.1877 cm/s. The test solves the actual unprojected speed
residual by bisection with the other state variables held fixed.

| Steps | Relative speed error, c4436d2 | Relative speed error, 6a16ebf |
|---:|---:|---:|
| 4 | 0.037199 | 0.0028884 |
| 8 | 0.019211 | 0.00071222 |
| 16 | 0.0097663 | 0.00017704 |
| 32 | 0.0049244 | 0.000044149 |

The original observed orders are 0.953, 0.976 and 0.988.
The revised orders are 2.020, 2.008 and 2.004. The order band
of 1.8–2.2 comes from the existing D4 radiation test.

Large steps can still be inaccurate. A midpoint substep longer
than 2ℓ/(B+w₀/2) has a positive residual at zero speed. Its
constrained solution is zero, whereas the exact decay remains
strictly positive. The second-stage history is then negative.
The test checks both sides of this transition. No time limit
or new floor was imposed.

## Diffusion alone

With unit masses and conductance, the two free speeds obey
u′ = v(v−u), v′ = −u(v−u). The initial pair (0.6, 0.8) lies on
the unit circle. Its exact squared speed sum stays at one.
For angle φ measured from the u axis, tan((φ−π/4)/2) decays
exponentially at rate √2. These quantities are dimensionless.

The midpoint substep conserves the sum of squares up to the
nonlinear solve and rounding errors. The complete method has
a finite time error. The test integrates to time one, accumulates
the turbulent energy exchange and accounts for the difference
between the squared combined speed history and the combined
history of squared speed. The accumulated exchange agrees with
the energy change to rounding accuracy.

| Steps | Maximum speed error | Magnitude of turbulent energy change |
|---:|---:|---:|
| 4 | 2.299e−4 | 1.309e−4 |
| 8 | 5.708e−5 | 3.419e−5 |
| 16 | 1.424e−5 | 8.731e−6 |
| 32 | 3.556e−6 | 2.205e−6 |

The last refinement gives orders 2.001 for speed and 1.985 for
energy. The calculation tests the diffusion kernel and the history
identity in isolation. It does not establish temporal convergence
of the coupled cloud.

## Frozen pilot states

For each of 99 interior speeds at pilot steps 310–376, take the
duration of the following accepted step. Freeze the thermodynamics,
neighbouring speeds, mass fluxes and geometry at the starting point.
Compare both time discretizations with the exact scalar solution
using the same paired spatial operator. This isolates the timing
effect. Neither forecast reproduces the actual coupled update.

For fixed neighbours, the speed equation has the form

    dw/dt = a − b w − c w²
    a = (a_MLT² S)/ℓ + Σ λ_i w_i
    b = 2 U a_MLT/ℓ + Σ λ_i
    c = 1/ℓ
    λ_i = (incoming mass rate + K_i w_i) / M

Here a_MLT is the mixing-length velocity scale, S is the parcel
superadiabaticity and the sum covers the two neighbours. The
[paired flux](../README.md) defines K. The continuity subtraction
leaves only incoming advection. The exact solution integrates the
quadratic with 256-bit arithmetic and holds a decaying speed at zero
from its first contact when a ≤ 0.

The maximum [scaled stage residual](residuals.csv) from substituting
the solutions into Titan was 2.79e−16 or less. Its denominator
includes the magnitudes of the initial and final speeds and the
gross contributions of the source and flux terms. The 64-epsilon
allowance covers the different evaluations of these terms and the
quadratic root. The independent [checks](checks.txt) compare 402
diffusion and 30 advection tendencies with the earlier replays.

Neither scheme returned zero when the final exact speed was positive
in these 6,633 cases. The largest error divided by the greater of the
starting and final exact speeds was 0.1585% for endpoint evaluation
and 0.2173% for midpoint evaluation. These maxima occurred on
different faces. See the [selected data](selected.csv) for both
cases and the first interior speed at each sampled step. Speeds are
in cm/s, times in seconds and tendencies in cm/s².

At step 317 the first interior speed was 22.70393 cm/s. Over
27,994,221.5 s the exact frozen solution relaxed to 22.46592 cm/s.
The interval spans 8.538 times the local linear relaxation time
1/√(b²+4ac). The initial midpoint stage overshoots to 22.36381 cm/s.
An independent bisection of both stages gives these scaled errors
when dividing the same interval into equal steps.

| Steps | Endpoint | Midpoint |
|---:|---:|---:|
| 1 | 1.997e−5 | 2.173e−3 |
| 2 | 3.720e−5 | 2.393e−4 |
| 4 | 1.562e−5 | 2.014e−6 |
| 16 | 2.478e−6 | 2.060e−7 |
| 64 | 5.180e−7 | 1.275e−8 |

The higher order on a resolved interval does not guarantee smaller
errors for long steps. In particular, neighbouring speeds evolve
together in the cloud. The frozen relaxation time is conditional on
the neighbours remaining fixed. Do not infer a global timestep
restriction from this test.

## Reproduction

Use analysis 51e43a9, TRIAL 6a16ebf, the [original pilot](../../../../../README.md)
RUN, Julia 1.12.6, Python 3.11+ and one thread including BLAS.
Set HERE to this directory and OUT to a fresh absolute path.

```sh
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$TRIAL" \
  test/test_cloud_eddy_time.jl
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$TRIAL" \
  scripts/cloud_eddy_time.jl "$RUN" "$HERE/../../../../../prefix.sha256" "$OUT" 310 376 99
(cd "$OUT" && shasum -a 256 -c "$HERE/timing.sha256")
cmp "$OUT/residuals.csv" "$HERE/residuals.csv"
python3 -B test/check_eddy_timing.py "$HERE/../.." "$OUT/timing.csv" > "$OUT/checks.txt"
cmp "$OUT/checks.txt" "$HERE/checks.txt"
```

The 89 analytical checks passed. In the trial checkout the 382
smoke checks and all 17 checks selected by
`TITAN_GATES_ONLY=D4 bin/titan test production` passed.
`bin/titan run eulerian --nz 12 --steps 2 --out "$CHECK"` reached
5,000,000 s with a fresh CHECK directory. Use
`bin/titan status "$CHECK"` to verify the checkpoint. The full validation on
6a16ebf then passed in the clean trial checkout on Julia 1.12.6
with one thread including BLAS, existing compiled modules and -O0.

| Command | Checks passed |
|---|---:|
| `bin/titan test workflow` | 17 managed continuation, 21 bounds |
| `bin/titan test integration` | 746 frame recorder, 32 signed H₂ chemistry |
| `bin/titan test solver` | 12,309 |
| `bin/titan test production` | 190 |

A second fresh two-step Eulerian check reached 5e6 s with zero
rejections and error estimates 1.3054e−5 and 2.9967e−6. Its final
central temperature was 252.9183 K. Validation was paused during
other checks, so wall times include idle time. This tests 6a16ebf
in isolation. It leaves the combined response with the first-law
parcel derivative and a collapsing spectral cloud unverified.
