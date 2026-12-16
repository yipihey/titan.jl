# Which part of the cloud remap excites the inner wave?

The [follow-up comparison](motion/README.md) carries both molecular grids
and both minmod controls through 100,000 s and tests each LW residual
against the remaining equations, including rejected attempts.

**The initial velocity response is sensitive to how neutral H and H₂
are distributed inside a shell.** After 2,476.578184710289 s, the RMS
velocity difference between the 145- and 205-shell grids is 93.15 m/s
with minmod, 22.66 m/s with a parabolic thermal profile, and 1.95 m/s
when that profile also resolves the neutral partition. The latter is
the only one of these four reconstructions with a smaller discrepancy
on the finer pair. This tests one physical interval and cannot establish
convergence later in the collapse.

All runs start from Run 69 checkpoint 260 with the [same component
limitations](../../../README.md#what-changing-the-grid-alters). H⁻ and H₂⁺
start at zero. Convection and turbulence are absent. The origin stays
at zero and the static halo, surface velocity, gas kinetics, six radiation
groups, moving H₂ line exchange and ordinary Newton tolerance remain
unchanged. Each run is independent. None supplies a patched state for
the flagship calculation.

## Matched impulse

[Force components](support/faces.csv) · [Pressure jumps](support/jumps.csv) ·
[Common faces](support/matched.csv) · [RMS](support/rms.csv) ·
[Force variation and cost](support/summary.csv)

Split original shells 11–25 into 2, 4 or 8 equal radial widths.
Compare outer faces 10 through 25 at the same original enclosed masses
and the same final time, with zero low word in the compensated clock.
Every run accepted one step. The two middle columns are unweighted
RMS differences over the 16 faces in m/s. The last column gives the
maximum ratio of outward gas pressure acceleration to inward gravity
on **all** faces in that interval at initialization on 205 shells.

| Initial reconstruction | 115 vs 145 | 145 vs 205 | Peak support |
|---|---:|---:|---:|
| Minmod (`t`) | 54.76 | 93.15 | 3.017 |
| Bounded van Leer (`v`) | 27.38 | 46.67 | 1.876 |
| Parabolic density and temperature (`p`) | 13.50 | 22.66 | 1.378 |
| Same plus neutral H and H₂ (`m`) | 2.98 | 1.95 | 1.138 |

Support uses the original force stencil, area times the pressure
difference divided by the mean adjacent mass and gravity. An infalling
cloud need not have support equal to one. The independent acceleration
sum includes viscous stress, radiation, gas gravity and halo gravity.
The largest discrepancy from the measured velocity increment divided
by the step duration was below 4.36 × 10⁻¹² cm/s². Raw tables are in cgs.
The excess variation defined in the [earlier analysis](../../../density/endpoint/arrival/README.md#the-initial-force)
still increases with resolution even for `m`, from 0.004 to 1.677 and
2.666. Better agreement on common faces does not guarantee that every
new face behaves well.

At original face 17 on the 205-shell grid, the H₂ fractions on the two
sides change from 0.3241 and 0.4009 in `p8` to 0.3553 and 0.3642 in
`m8`. These fractions count hydrogen nuclei. The inward-to-outward
natural log ratio of density stays at 0.07201, while the corresponding
log ratio of pressure decreases from 0.12945 to 0.09188. The factor
P/(ρT) accounts for 0.04259 and 0.00496 respectively in this additive
log comparison. It includes all nonideal effects in the EOS. The
temperature term also changes slightly when gas energy is enforced.

The two finer molecular starts each needed 15 Newton corrections.
All ten other starts needed 12 each. In none of the 150 corrections
was LW the only failing equation. This comparison measures the initial
response. It gives no wall-time advantage for the molecular variant.

## Conservative reconstruction

1. At a common face fit a cubic in local radius to four volume
   averages, two on each side. Bound the inferred face value by
   the adjacent means to prevent a new extremum. In the radial
   integral a cubic times r² has degree five, so three Gaussian
   nodes suffice.
2. In each original cell let x run from zero to one in radius and
   use L + (R − L)x + Cx(1 − x). Its volume average fixes C. For a
   monotone profile the endpoint derivatives require |C| ≤ |R − L|.
   If the mean is too close to an endpoint, move the other endpoint
   just enough for equality. At an extremum the bounded monotone
   choice is the constant mean. Limiting may break face continuity.
   Integrate this profile over each child volume.
3. Apply the reconstruction to density and preliminary temperature.
   In `p` the number of each species per gram stays fixed in the
   original cell. In `m` apply the same volume reconstruction to
   H₂ number density. Compensate each extra molecule with two fewer
   neutral atoms locally. Reject a nonpositive inventory. This
   preserves nuclear abundances and charge without inducing any
   chemical reaction. Other species keep their original abundances
   per gram. Their possible contribution to residual pressure jumps
   has not been isolated.
4. Rebuild overlying columns and the equation of state. Apply one
   specific energy offset to each original shell's children so their
   mass-weighted mean equals the original gas energy. Invert the
   EOS to obtain the final temperatures. These may differ from the
   preliminary parabola. Face velocity and radiation retain the
   [previous interpolation](../../../README.md#what-changing-the-grid-alters).
   Subdivision changes the trapezoidal kinetic-energy quadrature.
   Its independently predicted change is checked separately.

The Python audit uses rational arithmetic and analytic radial moments
for density and H₂, independent of the floating-point quadrature.
The existing 64 machine-epsilon relative roundoff bound on integrated
mass is also checked on reconstructed child densities and whole-shell
inventories for every species. A zero total must be reproduced exactly.
The Julia checks include an analytic polynomial, strongly asymmetric
profiles, invalid neutral inventories, matching legacy inputs and
the final pressure, temperature and energy.

## Does grading alone cure the reversal?

[Step records](transition/history.csv) · [Velocity extrema](transition/peaks.csv) ·
[All attempts](transition/attempts.csv)

The separate [graded experiment](../README.md#test-of-the-inner-resolution-change)
uses minmod in both runs. It splits original shell 9 into two and 10
into four, keeping the eight-way split outside them. The two initial
states agree from shell 11 out. The first eight mass intervals are
identical, though the overlying columns can differ.

| First moving face through 80,000 s | 205 shells | 209 graded |
|---|---:|---:|
| Maximum velocity (m/s) | +92.31 | +248.99 |
| Time of maximum (s) | 74,913 | 74,736 |
| Minimum velocity (m/s) | −352.40 | −589.96 |
| Accepted steps through the upper bracket | 37 | 43 |
| Pressure retries, including initial trial | 3 | 5 |
| Retries driven by the central cell | 2 | 4 |

At step 26 the two times differ by 0.0072 s near 63,220 s. The
first moving face is already moving outward at 13.31 m/s in the
graded calculation and inward at 59.24 m/s in the original. These
are native samples. The table excludes samples beyond the cutoff
from the extrema but includes the bracketing step in the cost.
The central cell has zero direct artificial viscous heating in
both histories. Grading alone made the reversal larger. This test
cannot separate the change in the initial state from changes in
local resolution, viscosity length or the subsequent step sequence.

## Does this help once the timestep adapts?

[Costs and residuals](early/summary.csv) · [Rejected trials](early/retries.csv) ·
[Bracket sensitivity](early/rms.csv) · [Direct losses](early/heating.csv)

Restart from the original snapshot with a new target of 280,078.94998916204 s.
The first molecular state and radiation boundary match the short
trial byte for byte. No state from the short trajectory is imported.
Compare through the first accepted sample bracketing 25,000 s.

| Grid | Lower and upper times (s) | Accepted steps | Retries | Accepted corrections | Rejected corrections |
|---|---:|---:|---:|---:|---:|
| 205 minmod | 23,306–25,825 | 10 | 1 | 84 | 14 |
| 209 graded minmod | 23,306–25,825 | 10 | 1 | 84 | 14 |
| 205 molecular | 23,034–26,376 | 7 | 0 | 64 | 0 |

The molecular run accepted the full first trial at 5,021 s, with
the largest log pressure change 0.09419 in shell 49. The two
minmod runs rejected their 5,000 s trials before accepting half that
duration. The molecular run used 34 fewer corrections through the
bracket. This compares numerical work on nearby time intervals and
does not measure wall time. LW never failed alone, including retries.

Across the four pairs of bracketing samples on the two 205-shell
grids, the RMS velocity difference over faces 10–25 ranges from
279 to 344 m/s. This comparison is between different reconstructions
at one resolution. The small 1.95 m/s difference in the first table
compares two resolutions of the same reconstruction at a much earlier
time. The cloud remains sensitive to the initial remap. Check a second
resolution of the molecular calculation before attributing the later
velocity structure to physical collapse.

## At 100,000 seconds on the original fine grid

[Timing and errors](front/summary.csv) · [RMS at the bracket](front/rms.csv) ·
[Retried steps](front/retries.csv) · [Parent averages](front/bracket.csv)

The 205-shell minmod grid brackets this time at 99,907 and 101,013 s.
Of seven rejected trials, all were due to pressure and five were
in the central shell. Of the 492 accepted-step corrections, LW led
123 but never failed alone. Group 2 led all 67 final corrections.
For the first samples beyond 100,000 s the relative pressure RMS
falls from 5.50% to 2.95% with refinement, whereas velocity RMS
changes from 181.6 to 185.6 m/s. Trying all four combinations of
bracketing times gives 165.0–205.1 and 177.9–205.3 m/s respectively.
The overlap precludes a claim of improvement in velocity at this
time. The molecular archive for this interval is in the follow-up study.

## Reproduction

Run in a clean verification checkout with the [parent environment](../../README.md#reproduction)
and use new output paths.

```sh
bash test/verify_ion_pressure_start.sh "$OUT/check"
bash test/verify_ion_pressure_start.sh "$OUT/cold" "$IV" "$TABLES"
```

The first command checks archive hashes and independently reconstructs
the dynamics, chemistry, radiation budgets and tables. It uses the
earlier first steps, the new `impulse` and `partition` archives,
the `fine` suffix of steps 38–66 with retries, and the `graded`
prefix, plus seven molecular steps in `early.tar.xz`. The second
also reconstructs the inputs and repeats the
molecular first step and the last graded step from a cold process.

For new starts follow the [original launch command](../../../README.md#reproduction).
Use solver `4a8c9a74` with the pinned project manifest and a single
Julia and BLAS thread. Driver revisions for `t`, `v`, `p`, `m` and
`g` are respectively `7c0d9ec4`, `2bd73498`, `5fc0f4e0`, `9ac84b10` and
`7eaba339`. Extract each driver's test and scripts directories as in
the cold command, with a link to this checkout's docs. Pass the
subdivision count followed by `true`, `vanleer`, `parabolic`,
`molecular` or `graded`. The matched impulse uses limit 0.1 and target
2476.578184710289 s. The long controls use 0.1 and 280078.94998916204 s.
Never append the short trial to a different trajectory.
