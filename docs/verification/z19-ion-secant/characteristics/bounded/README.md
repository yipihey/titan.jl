# Keeping the angular history finite during collapse

The [initial transport test](../README.md) projected 720 MB of profile
data at Run 63 step 759. The complete 1,518-interval test reached
11,249,151 pieces at its endpoint, exactly the predicted count.
This experiment bounds the number of linear pieces on each directed
half chord, adds pressure moments, and tests whether that reduction
changes the physics inferred from the radiation.

The [coupled cloud trial](../coupled/README.md) uses the bounded
moment history for the optically thin startup and checks the scalar
and angular budgets independently.

**Scope.** The early cases use the recorded sources from both coupled
replays through step 23. The long cases are prescribed material tests
on the actual 759 accepted timestep durations. Re-evaluate extinction
and signed group 1 emission at each pinned endpoint with the original
solver, including radiation force work and the existing opacity tables.
All 2,300 extinction values and 2,300 emission values from steps 1–23
match the archived BDF stage traces exactly. Hold each endpoint over
both positive quadrature intervals in the [long record](endpoints.h5).
This exercises the rapidly changing opacity, shell geometry and time
resolution. The missing intermediate material states prevent a claim
of reproducing the coupled trajectory or explaining its retries.

## What the storage limit changes

In the [full comparison](summary.csv), zero capacity denotes the
unrestricted control. The reduced method processes one directed
segment at a time. As each strip arrives, if the segment exceeds K
strips, remove the least costly interface among the current K+1.
This is a local, ordered approximation. It never moves a boundary
between a dark interval and a nonzero signal. The reduction fails
explicitly if the chosen capacity cannot preserve the gaps.

For two adjacent linear strips with normalized widths u and v, means
a and b, and half differences A and B, the least squares projection
onto a single line has

    mean = ua + vb
    half difference = u² A + v² B + 3uv(b−a).

This preserves both the integral and first spatial moment. Limit the
slope when necessary to keep the new endpoints within the original
range, preserving the integral. Rank merges by the sum of the two
trapezoidal integrals of the absolute change. Each bounds the true
integral because absolute error between lines is convex. No physical
source, opacity or acceptance tolerance enters this ranking.

Only the accepted angular history is reduced. A subsequent residual
must use a read-only copy and rebuild the unprojected candidate on
acceptance. With N shells the retained field has at most K N(N+1)
pieces. A natural sweep adds at most N(N+1) before reduction.
Optical subdivision adds temporary pieces. We measure both counts.
The limit applies to retained angular data. Source records, diagnostic
arrays and compilation are additional costs.

For pressure, multiply the mean of each half chord by Titan's annular
integral of μ² over the shell volume. Divide the sum by the shell
volume. Apply this to both the terminal intensity and its time average.
The stored pressures exclude the isotropic bath. Add one third of
the bath before forming an Eddington factor with the corresponding
total energy. Angular quadrature remains a separate approximation.

## Measured cost and differences

The method named `moment` projects the outgoing profile onto 1 and
2u−1 over each strip. Subtracting the constant part of the formal
solution leaves two basis functions, u exp(−yu) and u w(yu), where
y is extinction times the variation in travel distance. Their
projections use the same exponential integrals and small-depth
series as the [original formulation](../README.md#discretization-and-conservation).
The original `secant` variant joins endpoint values while preserving
the mean. A sharp change near one endpoint can give that version an
excessive slope in the rest of the strip.

| Long run with moment projection | Peak pieces retained | Largest field | Sweep plus reduction | Peak local energy change |
|---|---:|---:|---:|---:|
| Unrestricted | 11,249,151 | 392 MB | 57.7 s | reference |
| K = 32 | 313,672 | 17 MB | 10.4 s | 1.02 × 10⁻³ |
| K = 64 | 602,218 | 32 MB | 15.3 s | 9.85 × 10⁻⁵ |
| K = 128 | 1,133,444 | 48 MB | 24.8 s | 6.68 × 10⁻⁷ |

The last column is relative to local infrared excess in the unrestricted
moment projection. For K = 128 the peak change in terminal Eddington
factor is 2.22 × 10⁻⁸. Peak process RSS dropped from 2.42 GB to 0.92 GB.
[Costs](cost.csv) are per replay with a single Julia thread and concurrent
runs on this machine. They exclude input, output and the gas solver.
Reported field bytes include allocated vector capacity. The source
and comparison arrays in this test retain all times for analysis.

The [local comparisons](differences.csv) include terminal energy,
interval mean energy, both pressures and both Eddington factors.
Normalize each energy or pressure change by the corresponding
reference energy, above the bath or including it (`_total`). Factor
changes are absolute. Face powers divided by c use face area times
the interior shell's interval mean reference energy as scale, either
total (`power`) or above the bath (`power_excess`). In the summary,
storage uses volume-integrated absolute differences divided by the
integral of absolute excess. Escape uses cumulative differences,
pulse the difference in one interval, both divided by cumulative raw
emission. In opaque gas that scale can be enormous. Local comparisons
and the following independent check carry more information.


For the early refined trajectory (180 intervals), K = 128 changes
local excess energy by at most 2.33 × 10⁻⁸ and cumulative escape by
3.00 × 10⁻¹⁰ of cumulative emission. The same cap on the long
moment run gives a worst normalized shell residual of 1.20 × 10⁻¹⁵
or less and a global gap below 2.84 × 10⁻¹⁵ of emitted energy.
These conservation checks alone miss errors in flux. For example,
the long secant replay at K = 64 changes the excess energy in shell
32 at interval 1458 by 0.559% despite a global gap below 3 × 10⁻¹⁵.

## Independent integrations near the sudden reduction at step 741

Trace back from each sampling point to the initial condition or
boundary using the formal solution in each successive material slab.
This uses no forward histories. Integrate the terminal excess energy
and pressure over distance and the net power through the shell's
outer face over time. Both solvers use the same annuli, shell
geometry and piecewise constant material records. There are 25
checks per method, shells 27, 28, 29, 32 and 33 at intervals 1457,
1458, 1459, 1481 and 1501. Intervals 2s−1 and 2s correspond to
saved step s. The [original solver](../../newton/infrared/cliff/README.md)
encountered the sudden timestep reduction at 741.

The [quadrature study](gauss.csv) uses four Gauss points per panel
with the mapping u²(3−2u) to resolve both ends of a chord or interval.
Increasing the panel count from 64 to 256 changes energy by at most
4.81 × 10⁻¹⁰, pressure by 3.08 × 10⁻¹⁰ and power by 1.41 × 10⁻⁷
in relative terms. These differences measure quadrature sensitivity.
They give no rigorous bound on the error. The [signed comparisons](backward.csv)
divide forward minus reference by the 256-panel result. The last
three columns use the 64-panel value in place of the forward one.

| Method | Peak relative energy error | Pressure | Face power | Sweep plus reduction |
|---|---:|---:|---:|---:|
| Secant K = 64 | 5.76 × 10⁻³ | 8.21 × 10⁻³ | 4.36 × 10⁻³ | 15.3 s |
| Moment unrestricted | 9.72 × 10⁻⁵ | 1.80 × 10⁻⁴ | 4.19 × 10⁻³ | 57.7 s |
| Moment K = 128 | 9.72 × 10⁻⁵ | 1.80 × 10⁻⁴ | 4.19 × 10⁻³ | 24.8 s |
| Layer 4 K = 64 | 1.61 × 10⁻⁵ | 2.12 × 10⁻⁵ | 1.66 × 10⁻³ | 87.9 s |
| Layer 8 K = 64 | 4.43 × 10⁻⁶ | 8.77 × 10⁻⁶ | 8.22 × 10⁻⁴ | 111.5 s |
| Layer 16 K = 64 | 8.88 × 10⁻⁷ | 1.51 × 10⁻⁶ | 1.83 × 10⁻⁴ | 152.3 s |

The worst power discrepancy in each row is at shell 28 in interval
1481. Even the unlimited moment projection underestimates this flux
by 0.419%. This implicates resolution of the outgoing profile.
The layer trials bisect strips with varying flight length until
m χref Δℓ ≤ 1 + τ, where τ is the smaller optical depth and m
is the layer parameter. This resolves optical depth on a unit scale
near the face and a relative scale at depth. Subdivision stops at
τ ≥ −log(eps(Float64)), where incident transmission is below one
unit of roundoff at unity. Emission and absorption are still evaluated.
The reference opacity is fixed during differentiation. Values of
m = 1 and 2 left the maximum power discrepancy unchanged. Layer
differences in summary.csv and differences.csv include both optical
refinement and storage reduction relative to the unrestricted moment
calculation without subdivision.

Early subdivision tests failed on unresolved knots at intervals
583, 608 or 661. Subtracting half the width from the upper endpoint
lost the low word of the interval. Using both words of each endpoint
for the midpoint allowed all layer trials to finish. The most
resolved variant reached 833,417 temporary pieces. It costs over
six times as much as the K = 128 moment run. Quantify the effect
on the gas equations and check angular convergence before selecting
a production method. No solver or controller change is made here.

## Restart

Merging can mix light of different ages. The cumulative crossing
argument for the unrestricted profile need not survive projection.
One interval longer than a diameter still clears the old field
before reduction. The last such interval through step 740 was 181.
A fresh process starting there matches all five arrays of terminal
and average energy and pressure and interval face power from
interval 1480 through 1518. The [digests](restart.csv) also check
the angular history at 1480, 1481 and 1518. This is an exact restart
of the prescribed K = 128 moment test. It still replays many
intervals and does not address restart of a coupled material solve.

## Reproduction

Use the [parent setup](../README.md#reproduction) and a new OUT.
The endpoint file uses one column of emission and extinction per
saved step and one length in cm per interval. The two early secant
runs use the original stage sources for 46 and 180 intervals.
The early moment run uses the latter. Cost measurements vary.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S")
dest=docs/verification/z19-ion-secant/characteristics
bd="$dest/bounded"
bc="$OUT/study"
mkdir "$bc"
cp "$bd/endpoints.h5" "$bc/endpoints.h5"
run_series() {
    local name=$1 file=$2 method=$3 k
    shift 3
    mkdir "$bc/$name"
    for k in "$@"; do
        "${j[@]}" scripts/cloud_ir_memory.jl "$file" "$bc/$name/$k" "$k" "$method"
    done
}
run_series base "$dest/sources-1.h5" secant 0 8 16 32 64
run_series fine "$dest/sources-2.h5" secant 0 8 16 32 64
run_series long "$bc/endpoints.h5" secant 0 8 16 32 64 128
run_series early "$dest/sources-2.h5" moment 0 32 64 128
run_series moment "$bc/endpoints.h5" moment 0 32 64 128
for m in 1 4 8 16; do
    run_series "layer$m" "$bc/endpoints.h5" "$m" 64
done
run_series layer2 "$bc/endpoints.h5" 2 64 128
"${j[@]}" test/test_ir_memory.jl
"${j[@]}" test/check_ir_memory.jl "$bc" "$dest" "$bc/tables"
"${j[@]}" test/check_ir_backward.jl "$bc/endpoints.h5" "$bc/gauss.csv" 4 16 64 256
"${j[@]}" test/compare_ir_backward.jl "$bc" "$bc/gauss.csv" "$bc/backward.csv"
for mode in full restart; do
    "${j[@]}" test/check_ir_bounded_restart.jl "$bc/endpoints.h5" "$bc/moment/128" "$bc/$mode.csv" "$mode"
done
cmp "$bc/full.csv" "$bc/restart.csv"
for x in gauss backward restart; do
    cmp "$bc/$x.csv" "$bd/$x.csv"
done
for x in summary differences; do
    cmp "$bc/tables/$x.csv" "$bd/$x.csv"
done
```

To regenerate the material file from Run 63, set Y, TABLES and pin
as in the parent setup. The script verifies the archived data before
and after reading them and checks the early BDF coefficients.

```bash
"${j[@]}" scripts/cloud_ir_endpoint_sources.jl "$TABLES" "$Y" "$pin" "$dest/sources-1.h5" "$OUT/verified.h5"
h5diff -q "$OUT/verified.h5" "$bd/endpoints.h5"
```
