# Why does the inner velocity reverse earlier on the fine grid?

The largest difference in the sampled velocity budget at 0.5146 R☉
is **weaker inward artificial viscosity**. It accounts for +4.42 of
the +5.73 km/s difference in velocity change over the main reversal
interval. The longer duration accounts for +0.60 km/s across all
terms together. These are two partitions of the same change and
should not be added. The histories are coupled. This comparison
alone cannot identify the cause of the different thermal histories.

## Integrated motion at the same enclosed masses

Use the [parent experiment](../README.md) crossings of 0.0025 and
0.0030 M☉ within 0.8627 R☉. The interval lasts 30,473 s on Run 100
and 38,768 s on Run 101. The shared face at 0.5146 R☉ is face 13 on
the original grid and 26 on the fine grid. Its velocity changes from
−4.359 to −4.405 km/s on Run 100 and −5.133 to +0.550 km/s on Run 101.
Positive velocity is outward.

| Contribution (km/s) | Run 100 | Run 101 | Fine minus original | From mean acceleration | From duration |
|---|---:|---:|---:|---:|---:|
| Gravity | −60.236 | −88.056 | −27.820 | −10.202 | −17.618 |
| Gas and turbulent pressure | 82.028 | 110.959 | 28.931 | 5.897 | 23.034 |
| Gravity, pressure and radiation subtotal | 21.792 | 22.903 | 1.111 | −4.305 | 5.416 |
| Artificial viscosity | −18.016 | −13.597 | 4.420 | 8.326 | −3.907 |
| Momentum advection | −4.035 | −3.291 | 0.744 | 1.645 | −0.901 |
| Changing dual mass | 0.212 | −0.330 | −0.542 | −0.536 | −0.006 |
| Measured change | −0.046 | 5.683 | 5.729 | 5.128 | 0.602 |

Radiation alone contributes less than 0.000006 km/s here. The last
two columns use the symmetric product identity for each velocity
contribution V = a t. Its difference is the mean of the two durations
times the difference in a, plus the mean of the two a values times
the difference in duration. For viscosity the two inferred mean
accelerations are −59.12 and −35.07 cm/s².

The [sampled history](motion.csv) covers five faces and three intervals.
For each pair of endpoints, form the dual mass M from half the sum of
the adjacent shell masses. Multiply each saved acceleration by M,
interpolate the resulting forces, M and face velocity linearly in
time to the two crossing boundaries and integrate the forces with
the trapezoid rule. The velocity contribution is each impulse divided
by the interval mean M. Add −mean(u) ΔM / mean(M) because the conserved
quantity is M u. Apply this rule on every interval before summing.

The signed difference `gap` between measured Δu and the estimate uses
the net acceleration saved before rounding individual terms to Float32.
The sum of absolute interval gaps is 0.00318 and 0.00307 km/s at this
face in the main interval. This includes endpoint quadrature, clipping,
rounding and solver residuals. It does not bound the error in each
force or establish convergence. Velocities and their contributions
in both CSVs are in cm/s. Durations are seconds and crossing masses
are in solar masses.

At each saved endpoint, an independent quadratic tensor stress
reconstruction reproduced the exported viscosity acceleration at
Float32 precision. Combining the two fine shells on each side of
the same face conserves mass and retains the shared velocities.
Recomputing the force and the mass it accelerates gives
`shared_viscosity` = −62.41 km/s on that trajectory. This isolated
change is much larger than the difference between the evolving
grids. It omits feedback on densities, velocities and the pressure
gradient. The shared value is outside the velocity budget.

## What actually changed in the controlled step?

The [stage check](quadrature.csv) uses the saved TR and BDF2 states
of the four coupled trials at Run 100 step 713. This is a later
interval, when the original grid itself reverses. It covers 313.10 s.
We re-evaluate the momentum terms at each stage including the
extrapolated BDF momentum. No update is applied. Line cooling enters
the energy equation and is already reflected in the saved trial states.
These momentum terms do not require another line solve.

| Change from two widths to one, face 13 (cm/s) | One step | Two half steps |
|---|---:|---:|
| Viscosity | 24,487.63 | 24,485.64 |
| Gravity | 4.07 | 3.42 |
| Gas pressure | −9.13 | −3.06 |
| Turbulent pressure | −0.13 | −0.11 |
| Advection | 70.96 | 72.44 |
| Changing mass | −38.05 | −38.28 |
| Total | 24,515.34 | 24,520.06 |

The viscosity term accounts for 99.89% and 99.86% of these changes.
The thermal response also matters. In shell 13 in the two-half-step
comparison, the shorter length reduces direct viscous heating from
5.25 × 10³⁷ to 6.51 × 10³⁶ erg. Gas compression work falls from
6.28 × 10³⁹ to 3.90 × 10³⁹ erg. The compression change is much
larger than the direct heating change. The three energy columns
are in erg and include only compression, viscous heating and the
spatial compatible gravity correction. They exclude the quadratic
binding history, kinetic transport, other heat sources and fluxes.

For each substep the two weights in seconds are γ(1+B) Δt and C Δt,
with γ = 2 − √2, B = (1−γ)² / [γ(2−γ)] and C = (1−γ)/(2−γ).
Multiply each [sampled stage acceleration](impulses.csv.xz) by
its stage dual mass before applying these weights. Use the same
mean-mass identity as above. Here `net` is the sum of forces divided
by the mean mass after integration. The stage diagnostic itself is
the negative momentum residual divided by stage mass. Its integrated
contribution is `excess`, so `roundoff` is `gap + excess`.
`pressure_roundoff` compares the combined pressure term with gas and
turbulence summed separately. `stage_error` checks the alternative
normalization by final dual mass. The largest absolute value of any of
these three arithmetic differences across 28 comparisons is below
2.4 × 10⁻¹⁰ cm/s. These checks support the local attribution. They
supply no basis to change the production viscosity.

## Investigating reversals in the explorer

Choose **Outer face velocity estimate** or probe `u_outer_est`.
The original velocity plot uses the shell mean. For a regular sphere
with those means and no recorded outer velocities, start with u₀ = 0
and compute uᵢ = 2 meanᵢ − uᵢ₋₁. The field `u_outer_width` sums the
Float32 spacings of the means since each stored mean can differ by
half a spacing and its coefficient is two. At powers of two use the
larger spacing. Zero and subnormal samples use 2⁻¹⁴⁹. A binary64
rounding allowance covers the recurrence. A missing mean invalidates
all later faces. Any central velocity error propagates separately
with alternating sign. The width measures arithmetic precision under
the stationary-centre assumption. It excludes solver and mesh errors.

The 375-pixel browser check covers 55,694 faces. All tested
checkpoints had zero central velocity. Every difference from the
checkpoint was within the displayed half-width. The largest absolute
errors were below 1.052, 1.199 and 0.651 cm/s for Runs 100, 101 and 104.
Tests also read the panel, probe, profile and history CSVs and
fixed-mass values at the selected interface after loading each run.
A refresh retained both the estimate and its width. The hover tests
passed at widths 375, 760, 1064 and 1300 pixels.

## Reproduction

Use the [parent checkout and environments](../README.md) including
the thread limits. W is a fresh directory containing `native`,
`input` and `coupled` from those instructions or from the verified
parent archive. H is the solver checkout at d8a19c71. From the
verification checkout run

```sh
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/apertures/impulse
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3 -B -m unittest test_aperture_impulse test_aperture_history test_cloud_momentum test_cloud_viscosity
python3 -B scripts/aperture_impulse.py "$R100" "$R101" "$W/native" "$W/motion.csv" \
  15 12,13,14,15,16 0.002 0.0025 0.003 0.0031
julia --startup-file=no --compiled-modules=existing --project="$H" -O2 -t1 \
  test/aperture_impulse.jl "$LIT" "$W/input" "$W/coupled" "$W/impulses.csv" 713 10 16
python3 -B test/check_aperture_impulse.py "$W/input" "$W/coupled" \
  "$W/impulses.csv" "$W/quadrature.csv" 713 10 16
xz -dc "$d/impulses.csv.xz" | cmp - "$W/impulses.csv"
cmp "$W/motion.csv" "$d/motion.csv"
cmp "$W/quadrature.csv" "$d/quadrature.csv"
```

For the browser check, use Node with Playwright and Chromium. Set
URL100, URL101 and URL104 to local explorer pages with the
corresponding runs selected. R104 is the managed Run 104 directory.
The existing hover check also uses Chrome.

```sh
python3 -B test/face_speed_reference.py "$R100" "$W/native/base/prefix.sha256" "$W/base.json" 560 800
python3 -B test/face_speed_reference.py "$R101" "$W/native/fine/prefix.sha256" "$W/fine.json" 560 765
python3 -B - "$R104" "$W" <<'PY'
from pathlib import Path
from cloud_prefix import collect,publish
import sys
root,out=map(Path,sys.argv[1:])
publish(out/"through2150",collect(root,2150,start=1862),True)
PY
python3 -B test/face_speed_reference.py "$R104" "$W/through2150/prefix.sha256" "$W/live.json" 2120 2150
node test/explorer_face_speed.cjs "$URL100" "$W/base.json" 13 713
node test/explorer_face_speed.cjs "$URL101" "$W/fine.json" 26 693
node test/explorer_face_speed.cjs "$URL104" "$W/live.json" 28 2150
node test/explorer_hover.cjs "$URL104"
```
