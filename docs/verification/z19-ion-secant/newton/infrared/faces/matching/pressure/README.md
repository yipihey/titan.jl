# Does the angular pressure survive the flux correction?

**Total power alone is insufficient.** In a smooth opaque core,
matching the power can leave a 0.14 absolute error in the ratio
of radial radiation pressure to energy density, f = K/J.
In the [Run 63 experiment](../README.md) both angular sampling
and a change to the outgoing angular distribution alter f by
about 0.002 near the transition. They are separate sensitivities.
None of these tests supplies a simulation error bar or a replacement
angular history.

## Angular resolution on actual cloud stages

The [independent calculation](../../../../../../../../scripts/cloud_ir_subdivide.py)
reintegrates all 42 completed stages from 580 to the clock of 599.
Each projected annulus is divided in equal increments of tangent
height. Each subannulus uses its own projected area, mean path length
and integrated radial pressure weight. Keep the recorded old intensities
on those subdivisions, the original stage coefficients and lab powers.
Recompute the matching gain from the new outward and inward powers at
every face. No radiation pressure change is fed back into work, flux or
gas equations. These are separate formal solutions for each stage.

| Subannuli per original ring | Max absolute Δf | Max relative ΔJ | Max relative Δ outgoing ray power at shell 28 |
|---:|---:|---:|---:|
| 1 | 0.002431 | 1.297% | 1.851% |
| 4 | 0.000266 | 0.1132% | 0.1616% |
| 16 | 0.0000177 | 0.00715% | 0.0102% |

Reference values use 64 subannuli. The [first two maxima](maxima.csv)
span all 4,200 shell-stage pairs. The largest change in f occurs in
shell 29 and the largest change in J in shell 28. J here is the raw
angular mean before the streaming correction. The corrected mean
changes by less than 1.2 × 10⁻¹³ of the original J because the power
and sources are fixed. The table uses the net raw [ray power](shell28.csv)
before matching at the outer face, normalized to the 64-subannulus
value there. For comparisons over the full grid, where net powers
can vanish, the CSV column `flux` uses area times the reference J.

A further [256-subannulus check](check.csv) on the first and final
stages gives a maximum change from 64 of 1.12 × 10⁻⁶ in f over
shells 27–30. This does not resolve the variation of stored
intensity within one path or the formation of a new radiation field
during a coupled evolution. In particular, a small angular error
at fixed shell sources can coexist with a large spatial error.

Initially the independent pressure calculation failed the single-ring
agreement check in shell 50. A tiny projected beam subtracts nearly
equal cap integrals there. The revised integral factors the difference
of the two heights, uses the angle difference directly and integrates
a convergent series near tangency. The original 10⁻¹² numerical
agreement test on the single-ring calculation now passes throughout.
Remote narrow beams and grazing incidence have independent tests.

## Analytic spherical benchmark

The [Julia test](../../../../../../../../test/test_cloud_ir_quadratic.jl)
uses a unit core, an exterior out to radius 2, a uniform bath of 0.01
and a backward Euler stage of length h = 4. All lengths are in units
of core radius. Intensities are in units of 4πI/c. For core extinction
χ the effective inverse length is a = χ + 1/h. The old isotropic
intensity and material source function both have the excess

```text
S(r) = a (1 − r^p) / p,     p = 2 or 4.
```

The two sources have the same surface slope. The quadratic case
is exactly representable by interpolation in r². The quartic case
tests curvature. Outside, the extinction and old excess vanish,
so a beam decays as exp(−s/h). For a chord crossing the core at
direction cosine μ, solve dI/ds = a(S−I). The excess at exit is
C(μ) − C(−μ) exp(−2aμ), where

```text
C₂(z) = z − 1/a
C₄(z) = z − (1+2z²)/a + 6z/a² − 6/a³.
```

These follow by differentiating the polynomial along the ray until
the series terminates. A direct integral over the full chord checks
both expressions. Independent area and path quadratures give
surface power and envelope energy and pressure. The 64- and 128-node
values must agree within 10⁻⁸ relative, well below the reported
shape differences. The energy identity is P(1) = P(2) + E/h for
power divided by c and integrated excess energy E. Checks on
dimensionless order-one powers allow 10⁻¹² for accumulated roundoff.

### Prescribing all interior face powers

For each χ in 4, 32, 512 and each core resolution from 4 to 128
shells by factors of two, prescribe the analytic core power on all
its faces. Leave the exterior flux to the sweep. This exercises
the actual [angular correction](sphere.csv) under prescribed forcing.
It also forces exact powers at thin and mixed faces where a coupled
solve could choose a different power.

Of 36 cases, 28 yield a nonpositive corrected mean with the original
sweep and 10 with distributed matching. Those results are marked
`physical=false`. The escaped power and `kgap` are still measured
before the failed correction. Integrated errors after it are absent.
For χ = 512 and 128 core shells the distributed solution is positive
for both profiles, with about 1.36% relative surface power error and
0.14 absolute error in f in the first exterior shell. The method
conserves energy here but does not recover the correct emerging shape.

### Holding the emerging power fixed

A separate [shape test](shape.csv) propagates beams with identical
core power through the same envelope. Each core annulus uses its
area-mean direction cosine at the surface. The exterior uses Titan's
half paths and pressure volumes. Compare four ways of assigning
angular intensities.

* **Constant** uses shell means and a common outgoing multiplier.
* **Gradient** uses the existing [radial source reconstruction](../../../../../../../../scripts/cloud_ir_reconstruction.jl)
  through two shell means before applying the multiplier.
* **Constrained** starts from the constant solution. In just the
  last shell add G times (r² − ⟨r²⟩), where the mean is by volume.
  Fit G to give the requested outgoing power. For a ray traversing
  length L with outer axial height z, the change per unit G is
  the integral from 0 to L of
  a exp(−as) [1 − ⟨r²⟩ − 2zs + s²] ds.
  A ray turning in that shell crosses both halves. Hold all deeper
  outgoing illumination fixed. Negative sources occur in **19 of
  36 cases** and negative rays in three. Retain them as failures.
* **Bounded** restricts G to the interval where the total source
  at both shell edges is nonnegative. The linear function in r²
  then remains nonnegative throughout. A common gain matches the
  remaining power. This is an explicit numerical experiment with
  the same shell mean. It introduces no fitted threshold or floor.

| Largest error over 36 cases | Constant | Gradient | Bounded |
|---|---:|---:|---:|
| Absolute f error in first exterior shell | 0.13836 | 0.09643 | 0.03257 |
| Relative surface power | 1.457% | 1.361% | 0.482% |
| Relative integrated excess energy | 4.411% | 4.109% | 1.456% |
| Relative integrated excess pressure | 4.697% | 4.378% | 1.310% |

The bounded fit improves all four measures in each pair in this
sample. It need not improve monotonically at each refinement.
It does not yet provide a conservative evolution of the internal
angular history or derivatives for the coupled solver.

## Shape sensitivity in the cloud

Apply the [frozen response](../../../../../../../../scripts/cloud_ir_gradient.py)
to the outer side of shell 27, keeping the history, interior incident
beam and total interface power fixed. Use the actual isotropic stage
source, including the bath but leaving the directional old excess
unchanged. Extrapolation in r² from shell 26 and 27 means gives a
negative outer source at every stage. The power-constrained slope
gives positive source endpoints throughout this sample. No numerical
bound is active. This only probes the effect on shell 28. A change
to the incoming hemisphere, pressure work or opacity could change it.

Over the [42 records](cloud.csv), the largest absolute change in f
is 0.001807. The largest absolute fractional change in the outgoing
ray power before matching is 0.1533%. The maximum change of f
between 32 and 128 angular subdivisions in this sensitivity is
8.32 × 10⁻⁷. The smallest outgoing annular intensity remains above
0.1007. This check does not determine the correct angular shape.

## Reproduction

Use the [matched replay environment](../README.md#reproduction),
including the full traces in `$l`. Run the Julia test in its own
single-threaded process with a fresh output path.

```bash
sd="$p/pressure"
sp="$OUT/source-shape.csv"
"${j[@]}" test/test_cloud_ir_quadratic.jl "$Y" "$sp"
cmp "$sp" "$sd/sphere.csv"
cmp "$sp.shape" "$sd/shape.csv"
python3 -B test/test_cloud_ir_chords.py
python3 -B test/test_cloud_ir_gradient.py
python3 -B test/test_cloud_ir_subdivide.py
python3 -B scripts/cloud_ir_gradient.py "$l" 8 32 128 | cmp - "$sd/cloud.csv"
python3 -B scripts/cloud_ir_subdivide.py --summary "$l" 1 100 1,4,16,64 | cmp - "$sd/maxima.csv"
python3 -B scripts/cloud_ir_subdivide.py "$l" 27 30 1,16,64,256 1 42 | cmp - "$sd/check.csv"
python3 -B scripts/cloud_ir_subdivide.py "$l" 28 28 1,4,16,64 | cmp - "$sd/shell28.csv"
```

The [test totals](tests.txt) cover analytic identities and diagnostic
consistency. Positive and failed model cases are reported separately.
