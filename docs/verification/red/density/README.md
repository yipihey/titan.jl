# Red infall, density reconstruction and the first acoustic crossing

This comparison uses the second output of [ABN02 Figure 2](https://arxiv.org/pdf/astro-ph/0112088#page=4).
See the [input audit](../README.md) for the red epoch, fixed earlier halo,
bath, sampled gas fields, exterior assumptions and data extraction.
These trials start nine Myr after the blue initial state. They cannot
supply the missing intervening evolution from z = 19.

## A continuous density from the two radial curves

Run 47 uses slopes of the tabulated enclosed gas mass in panel B.
Its change of slope at 0.0116 pc produces a density discontinuity.
Run 49 is an opt-in initial condition. It keeps the same flat central
density, core mass, outer radius and total gas mass. Between those two
radii it preserves the panel B enclosed mass at four features of the
measured infall and temperature curves. These features keep their
radii when the grid resolution changes.

| End of interval | Gas mass (M☉) | Multiplier on the panel A log slope |
|---|---:|---:|
| First local minimum of radial velocity | 220.16 | 1.14733 |
| Coldest gas | 922.85 | 0.94998 |
| Fastest infall | 3,346.42 | 1.07660 |
| Hottest gas | 7,016.81 | 0.88017 |
| Reservoir | 20,000 | 1.08800 |

The first sample of a tied minimum fixes its location. These mass
coordinates come from the plotted vertices. Shell samples can differ.
Within each interval starting at a, use ρ(r) = ρ(a) [n(r)/n(a)]^p.
Interpolate n as a power law between successive panel A samples.
The unknown p rescales the log slope without changing its sign.
Its mass integral decreases monotonically with p wherever n declines.
Solve for the positive root by bisection until no representable
Float64 lies between the bounds. The analytic integral uses expm1,
including the logarithmic limit at slope −3. Carry the endpoint density
into the next interval. Sample temperatures, species, velocities and
radiation from the new mass coordinates before the first step. The
solver has no subsequent smoothing or pressure correction.

Both curves describe averages of a three-dimensional flow. Their
joint interpretation as a spherical density and enclosed mass is an
assumption. The method preserves selected masses exactly and gives up
matching every panel B vertex. Over [42 measured radii](knots.csv)
from the plateau edge through the last sample inside the domain, RMS
fractional mass error is 2.39%. The largest error is +9.72% near the
first slope change. At 200 zones, half the sum of absolute changes
in shell masses is 400.875 M☉. The prescribed density at the inflow
increases 0.116%. This changes the mass flux by the same fraction.
The boundary files otherwise agree and the resolved configurations
are identical. The method requires an explicit gas mass, an exterior
beyond the temperature peak within panel A, and a decreasing density
solution in each interval. A short domain ending at 22.55 pc does
not admit this last constraint.

## Initial force checks

[Refinement](refinement.csv) keeps the same inner and outer faces,
splitting every logarithmic interval in half. The numbers below are
gas pressure acceleration divided by the magnitude of gas plus halo
gravity. Negative means inward. The ratio excludes viscosity, radiation
and advection. [The independent saved-frame audit](forces.csv) checks
gravity, mass, gas samples, bath and inflow and records the momentum
terms from the initial 200-zone frame.

| Zones | Minimum, Run 47 recipe | Minimum, Run 49 recipe | Maximum, Run 49 recipe |
|---:|---:|---:|---:|
| 200 | −44.38 | 0 | 4.65 |
| 399 | −84.05 | −0.00124 | 5.20 |
| 797 | −136.47 | −0.00132 | 5.45 |
| 1,593 | −284.74 | −0.00137 | 5.69 |

The reconstructed density is nonincreasing to roundoff. Small pressure
rises remain on fine grids. The gas composition and temperature still
follow their measured mass profiles. The largest outward force is
several times gravity. This experiment tests the effect of differentiating
a noisy mass curve and does not impose hydrostatic balance.

## Run 47 through step 40

The [accepted trajectory](control/reversal.csv) starts entirely inward
except at the origin. The first sampled positive velocity is at face
130 at 0.00907 pc and 124.8 yr. At 3,051 yr the fastest outward flow
is at face 126 at 0.00545 pc. At 5,429.6 yr the center has cooled to
218.92 K and 119 faces are expanding. The center reaches 204.24 K at
step 35 and rebounds to 304.73 K at step 40 (6,690 yr). The initial
plateau radius divided by the EOS sound speed of 1.685 km/s is about
5,364 yr. This scale is consistent with a crossing of the core.

The first two temperatures agree to 8.53 × 10⁻¹⁰ K. The maximum relative
difference in [u/r at the first two faces](centre.csv) is 1.41 × 10⁻⁷.
The largest turbulent pressure fraction is 1.55 × 10⁻⁷. No isolated
hot central cell is seen over this interval. One accepted timestep spans
1.38 million sound crossings of the first cell. The implicit method
can step over such timescales. Convergence of the oscillation still
requires an evolved resolution and timestep comparison.

The signed sum of [energy residuals](control/conservation.csv) is
−5.24 × 10³⁹ erg against 5.53 × 10⁴⁴ erg of escaping line energy.
The [line ledger](control/h2_stages.csv) has maximum reported relative
error 2.02 × 10⁻⁸. These checks cannot rule out overlapping emissivities.
The [solver history](control/solver.csv) totals 1,277 s across the first
40 steps including 317 s for the first step with compilation.
These are shared-machine wall times. Timing is excluded from accuracy
comparisons.

## First matched response

The [control](control-impulse.csv) and [integrated density](fit-impulse.csv)
checkpoints share a first step of 2,000,000 s. At face 130 both start
at −2,827.36 cm/s. In Run 47 this is the first face to reverse later.
The pressure contribution to the velocity increment falls from +1.5443
to +0.06991 cm/s. Gravity contributes −0.02964 cm/s in both.
The observed change falls from +1.5142 to +0.03976 cm/s, a factor
of 38.1. At face 132 the pressure contribution changes from −1.5399
to +0.05453 cm/s. All three measured velocities are still negative.

The impulse estimate trapezoidally integrates the two endpoint forces,
divides by the final dual mass and accounts separately for changes in
that mass. The largest discrepancy from the actual velocity increment
is 2.39 × 10⁻⁸ cm/s over the six samples. This localizes the immediate
change to pressure. The [matched comparison](matched/README.md) follows the velocity
reversal through 5,429.56 years.

## Reproduce the comparison

The baseline is the [Run 47 recipe](../README.md) through at least
step 40 using solver e8bbdcc5. Start Run 49 using solver
f88990ef899d7d68bc3b3cdea4d613c3a2f61d34. Both use Julia 1.12.6,
the same Manifest.toml and verified input tables. Set BASE to the Run 47
directory, FIT to a new directory and TABLES to the same literature root.
Use one thread per run including BLAS, Julia and GC. The installed Julia
wrapper adds --compiled-modules=existing -O2 -t1. Run 49 targets the
stored step 32 time, whose low component is zero.

```sh
set -eu
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
bin/titan run eulerian --red-density --cloud-msun 20000 --nz 200 --rtol 0.005 \
  --compatible-gravity-work --h2-tables "$TABLES" --cia --every 1 --snap 1 \
  --steps 128 --wall 2300 --until 1.7134386404043484e11 --out "$FIT"
```

Run the analysis commands in the checkout containing this report.
For a fresh reproduction, compare physical columns. Wall times, file
hashes and provenance identify the original files. The prefix check
below expects those exact files. Use a fresh analysis directory and
`--extend` to record a new prefix on a new run.

```sh
set -eu
here=docs/verification/red/density
python3 -B scripts/cloud_prefix.py "$BASE" 40 "$here/control"
python3 -B scripts/red_reversal.py "$BASE" 40 | cmp - "$here/control/reversal.csv"
python3 -B scripts/cloud_acoustics.py "$BASE" 1 40 --central-flow | cmp - "$here/centre.csv"
python3 -B scripts/abn02_initial.py "$FIT" | cmp - "$here/forces.csv"
python3 -B scripts/cloud_impulse.py "$BASE" 1 1 130 131 132 | cmp - "$here/control-impulse.csv"
python3 -B scripts/cloud_impulse.py "$FIT" 1 1 130 131 132 | cmp - "$here/fit-impulse.csv"
python3 -B scripts/red_landmarks.py "$FIT" | cmp - "$here/knots.csv"
julia --startup-file=no --project=. --compiled-modules=existing -O0 -t1 scripts/red_grid.jl | cmp - "$here/refinement.csv"
python3 -B test/test_red_profiles.py
julia --startup-file=no --project=. test/test_red_cloud.jl
```

The original catalogue links use `?run=run47&view=abn02-density`
and `?run=run49&view=abn02-density`. In any catalogue select
**ABN02 density and mass**. The circles use the nominal 1.22 hydrogen
masses per particle only for display. Squares are enclosed mass in M☉
on the right axis. These source points are restricted to step zero.

The [time refinement](time/README.md) compares equal clocks for the
integrated red profile through the first acoustic crossing.

The [spatial refinement](space/README.md) checks the initial forces on
two nested grids with identical time tolerance.

The [longer startup audit](settling/README.md) separates the intermittent
outward wave from a growing temperature contrast near the origin.
The [next ABN02 comparison](../third/README.md) gives the independent
reference, plotting conventions and explorer controls.
