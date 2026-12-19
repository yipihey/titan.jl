# Balmer exchange with responding hydrogen populations

At the three hotter optical maxima in Run 104, allowing hydrogen to
respond to the resolved line field restores much of the Balmer cooling
lost in the [fixed-population calculation](../README.md). At step 2257
the net power rises from 1.17 to 11.73 L☉. Of this, 11.70 L☉ goes back
into the continuum locally and only 0.0382 L☉ crosses the faces in
excess of the continuum-only test. The implied change in hydrogen
bound-free absorption at fixed group energy is −15.92 L☉. The next
physical check needs the continuum response as well.

This offline sensitivity test holds the incident radiation, gas state,
continuum source and opacity, electron density, neutral abundance and
ion reservoir fixed. It leaves the simulation and its checkpoints
unchanged. None of these powers is a correction to the emergent
luminosity. The [seventh peak](../next/README.md) remains small in
Balmer power compared with the 49.45 L☉ baseline continuum term.

## Seven optical maxima

All powers are in L☉. Group is the original group-2 Balmer contribution.
Fixed and Responding resolve the Doppler profiles with the same incident
light and geometry. Positive net line power cools the gas. Faces is
the signed sum leaving through the two boundaries in the responding
test, after subtracting the continuum-only solution. The last column
shows the change in the group-2 hydrogen bound-free absorption that
the new populations would imply.

| Step | Shell | K | Group | Fixed | Responding | Faces | Δ absorption |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1914 | 28 | 2576 | 0.000820 | −0.000482 | 0.001337 | 0.000329 | 0.0000067 |
| 1999 | 28 | 4607 | 37.881 | 1.9502 | 15.6488 | 0.01211 | −14.099 |
| 2023 | 29 | 2492 | 0.000584 | −0.000835 | 0.003294 | 0.001059 | 0.000197 |
| 2117 | 29 | 4540 | 33.761 | 1.5764 | 14.0623 | 0.02313 | −14.966 |
| 2155 | 30 | 2431 | 0.007633 | −0.001288 | 0.019219 | 0.005403 | 0.002523 |
| 2257 | 30 | 4513 | 29.857 | 1.1741 | 11.7333 | 0.03824 | −15.917 |
| 2313 | 31 | 2366 | 0.087855 | −0.001462 | 0.095149 | 0.02330 | 0.020318 |

In the hot shells the population of n = 2 falls by 6.65–7.94%.
At 2257 Hα alone changes from 0.0173 to 3.596 L☉. The absorption
change is only 0.0061% of gross continuum absorption. Large gross
terms nearly cancel, so the change matters on the scale of net cooling.
At all four cooler peaks the line term changes sign. The largest
relative level change at 2313 is a factor of 12.74 in population.
All seven net ionization rates remain negative, with their magnitudes
reduced by about 12–21%. These changes indicate a limitation of holding
the reservoirs fixed.

## Calculation and checks

The recorded 26-level H matrix P has outgoing rates along rows in
s⁻¹. The final row and column represent the ion. For every excited
level set total incoming and outgoing rates equal. Replace the ground
equation by neutral number conservation including the unresolved
tail tied to the top levels. Solve by pivoted elimination with 36
decimal digits to check cancellation in the original binary64 solve.
At the native populations, the largest absolute rate imbalance divided
by the sum of absolute terms is 4.27 × 10⁻¹⁶ or less. Solving the
unchanged equations reproduces all populations and the net ionization
rate to better than 2 × 10⁻¹¹ relative in these samples.

Use one fractional change y of profile-averaged photon occupation for
each upper shell n = 3…16, shared by its coincident transitions. For
each of 31 components add A times the incident occupation times y to
the downward stimulated rate. Multiply that increment by the statistical
weight ratio and occupation probability factor for the upward rate.
All other rates, including the escape factors, stay at their recorded
values. At each iterate recompute the populations, spontaneous power
Pₛ, net line power L at the incident field, and depth. Set D = Pₛ − L.
The [shell transfer](../README.md) returns net power R. Its profile
average must satisfy

    (L − R) / D − y = 0.

Newton steps differentiate the level equations and use linearity
in source contrasts. Only the derivative with respect to depth uses
a centered difference. The step 2⁻¹⁷ is near the cube root of binary64
epsilon. Tests compare the full directional derivative with separate
transfer solves at a hot and a cool peak. Negative occupations, inverted
lines, nonpositive populations or failure to converge stop the check.

Start with eight angle nodes per interval, 16 path pieces and one
six-point panel per thermal width. Refine to 16, 64 and two, keeping
the last coarse Jacobian while evaluating all residuals on the fine
grid. Require absolute fractional residual ≤ 10⁻¹² so that power
defects stay much smaller than changes under refinement. The largest
line defect is 2.01 × 10⁻¹² L☉ or less. The largest line energy budget
gap is below 6 × 10⁻¹⁶ L☉. Peak sums change by at most 0.030% between
grids. The 12-evaluation guard only detects nonconvergence. These
samples took at most six coarse and four fine evaluations.

[Peak results](peaks.csv) give powers in L☉ and rates ion and delta_ion
in cm⁻³ s⁻¹. Relative_n2 and max_relative measure population changes.
Relative_abs divides delta_bf by total gross group absorption. Native
and responding include the fractional neutral number error and the
largest scaled excited-level imbalance. Recovery measures the worst
relative level difference at zero shift. Ion_gap uses gross rates to
normalize the error in reconstructing the native net rate.
[Line results](lines.csv) include y as shift, radial line-centre depth,
the coarse power and each fine-grid budget. All comparisons use the
same saved shells without adjusting their temperatures or velocities.

## Replay

Python 3.12 needs only its standard library and this checkout. The
compact inputs retain all positive off-diagonal rates in lossless XZ,
the hydrogen levels, the fixed material state and just the Balmer
columns used here. The pack step verifies all seven complete optical
transition tables against their previously published hashes before
selection. It omits unrelated transitions. The two original power
tables supply the geometry, background and baseline line terms.

```sh
set -eu
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/optical/phase/exchange/shell/populations
w=$(mktemp -d)
export PYTHONPATH=test:scripts
(cd "$d" && shasum -a 256 -c SHA256SUMS && shasum -a 256 -c inputs.sha256)
python3 -B -m unittest test_balmer_response test_balmer_shell test_optical_exchange
python3 -B test/check_balmer_response.py replay "$d/input" "$d/.." "$w/result"
cmp "$w/result/peaks.csv" "$d/peaks.csv"
cmp "$w/result/lines.csv" "$d/lines.csv"
```

For the optional full extraction, set RUN104, LIT and D as in the
[atomic replay](../../README.md) with Julia 1.12.6. Use the same d and
w. The pinned files include only the seven events and their shared
configuration and provenance. The Julia observer checks the ordinary
triplet against an independent call of the same hydrogen solver before
collecting its rate matrix. The subsequent Python solve is independent
of that solver's elimination scheme.

```sh
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
test "$(git -C "$D" rev-parse HEAD)" = fd831f992e68da368b9c986de41b22e928c1544f
test -z "$(git -C "$D" status --porcelain)"
mkdir -p "$w/state/ck" "$w/state/pin"
cp "$d/prefix.sha256" "$w/state/pin/"
while read -r sha name; do
  cp "$RUN104/$name" "$w/state/$name"
done < "$d/prefix.sha256"
(cd "$w/state" && shasum -a 256 -c pin/prefix.sha256)
cmp "$D/Manifest.toml" "$w/state/Manifest.toml"
julia --project="$D" --compiled-modules=existing --startup-file=no -t1 -O2 \
  test/balmer_rates.jl "$LIT" "$w/state" "$d/events.csv" "$w/raw"
python3 -B test/check_balmer_response.py pack "$w/raw" "$d/.." "$w/packed"
diff -rq "$w/packed" "$d/input"
```
