# Infrared flux across the accretion flow in Run 63

**Shell 28 exports too much infrared power even on the accepted step.**
At the endpoint of step 595 the outward net power is 85.3% above
the maximum allowed by Titan's own annuli with the recorded inner
net power and prescribed stage sources. Even a looser bound that
allows continuous angles is exceeded by 22.7%. This is a spatial
transport inconsistency in the current discretization. The calculation
is experimental. Further evolution cannot establish the physical
history of the star with this issue unresolved.

## The two faces disagree

The [original failure](../README.md) led to an exact replay from
594 with the ordinary solver, including the repeated BDF endpoint.
The observer records the last source evaluation of **each** stage
that passes line closure, before rollback can erase a failed trial.
At 24.81 solar radii the flux comes from the first moment equation.
At 32.12 solar radii the solver strongly weights the ray power.
In the rejected BDF solve the two weights on the ray constraint
are 0 and 0.9762. They multiply residuals, so they are not fractions
of luminosity.

| Rejected BDF trial, [record 2](budget.csv) | Inner face | Outer face |
|---|---:|---:|
| Net ray power / c | 4.33955 | 3.44132 |
| Coupled lab power / c | 0.30464 | 3.36285 |
| Coupled / ray | 0.0702 | 0.9772 |
| Correction to the shell mean (erg cm⁻³) | −0.164323 | +0.003196 |

Power divided by c is in units of 10²⁴ erg cm⁻¹. Positive power
is outward. The angular mean 0.160107 becomes −0.001020 erg cm⁻³.
The energy discrepancy times the shell volume, effective extinction
and c reproduces the unscaled energy residual of 7.510 × 10³² erg/s.
The [face records](transition.csv) include the flux, advection and
pressure work. Independent chord integration checks both powers
and the stored angular mean. The duplicate trial reproduces all
reported numbers exactly.

On acceptance the solver makes the angular and scalar energies
agree by rescaling the directional means. That cannot propagate
a change in incident power through the material. The next face
still draws on a sweep illuminated by the original interior.

## Two necessary conditions

Use P for **net outward power divided by c**, a for extinction
plus 1/h, and h = c θ Δt, with Δt the stage duration. The
effective source q in total intensity units is the recorded
emission plus a times the background and the old directional
excess divided by h. This includes scattering, the group source
and the recorded work correction. The BDF history is extrapolated.
The tests hold all coefficients and histories fixed and allow
arbitrary nonnegative incident intensities at **both** boundaries.

1. **Production annuli.** Evaluate emission along each chord with
   zero incoming intensity. Call the resulting powers reaching
   the inner and outer faces Qᵢ and Qₒ. Include both legs of rays
   that turn inside the shell. Let T be the largest transmission
   from inner to outer face. Then

   ```text
   Pₒ ≤ Qₒ + T (Pᵢ + Qᵢ).
   ```

   With no exterior illumination the upper limit is attained by
   sending the required outward power through the most transparent
   annulus. Adding exterior illumination subtracts its entire power
   at the outer face. At most that power can return via the inner
   face or a turning chord. Transmission never exceeds one.

2. **Continuous directions.** The steady equation for the implicit
   stage has dP/dr = 4πr² (mean(q) − a E). A nonnegative angular
   distribution requires P ≤ 4πr² E at every radius. Multiply by
   w = exp(−a (R−r)) for outer radius R. Then
   d(wP)/dr ≤ 4πr² w max(q). Integrating the straight line joining
   w at the two faces gives an upper bound because w is convex and
   the recorded sources are nonnegative. For width D, inner radius
   uD, volume V and t = exp(−aD), this gives

   ```text
   φ = (u²/2 + u/3 + 1/12) / (u² + u + 1/3)
   Pₒ ≤ t Pᵢ + V max(q) [1 − (1−t)φ].
   ```

   This holds for the same shellwise medium with source bounded
   by the recorded maximum, including the angular history. It
   makes no claim about unresolved subcell gas structure.

The [independent tests](../../../../../../test/test_cloud_ir_chords.py)
include a central turning ray, a free radial beam attaining the
continuous bound and a direct search over incoming illuminations
attaining the discrete maximum. A pass is necessary, never sufficient.

## Refinement

We evaluated all 100 shells at all 33 recorded stage exits,
including the failed endpoint and its duplicate. Only shell 28
exceeds either upper bound. It exceeds both at every exit. The
largest ratio to the tighter limit elsewhere is 0.99949 or less.
For shell 28 the independent unshifted mean, ray powers and
energy balance agree within 6 × 10⁻¹⁶ on the raw ray scales.
The diagnostic guard of 10⁻¹² allows for summation over the disk
and direct subtraction of intensities. It is independent of the
solver tolerances.

| [Matched subdivisions](matched.csv) | E₂₈ (erg cm⁻³) | Outer power / discrete limit | Outer power / continuous limit | GMRES |
|---:|---:|---:|---:|---:|
| 1 | 0.00233058 | 1.85274 | 1.22702 | 298 |
| 2 | 0.00242507 | 1.85250 | 1.22633 | 221 |
| 4 | 0.00261166 | 1.85204 | 1.22496 | 235 |
| 8 | 0.00298226 | 1.85111 | 1.22217 | 399 |

The control reproduced the entire archived step. The remaining
trials subdivided the same 109,338.808 s and reached exactly
the same two-part clock. None of those substeps needed a retry.
The shell energy rose 28.0% from one to eight intervals. Its
successive differences grow, so these data cannot support a
converged value. The integrated escaped H₂ energy changed by
less than 7 × 10⁻⁸ relative. The [overall imbalance](resolution.csv)
increases with refinement. The [unscaled radiation residuals](radiation.csv)
also remain large in the thermally coupled core, a separate
[conditioning problem](../../../conditioning/README.md).

[Angular refinement](angles.csv) keeps the old half-chord means
and all medium coefficients fixed. Zero nodes denotes the solver's
mean path per annulus. For positive counts use midpoint integration
in the projected coordinate x, with impact parameter squared
b² − x² (b²−a²) in each annulus [a,b] and normalized weight 2x dx.
At 128 nodes the rejected endpoint ray mean changes from 0.16011
to 0.16083 erg cm⁻³. The corrected mean remains negative.
This last value is largely set by the fixed lab powers and
volume source through conservation. This quadrature test alone
cannot show what a new coupled trajectory would do.

## A boundary test

For a frozen shell only, keep the inward hemisphere unchanged
and rescale the outward hemisphere entering from the interior
to give the recorded inner **net** power. Propagate that change
along the same attenuating chords. At the failed endpoint the
outward intensity multiplier is 0.1938 and 50.77% of the power
change reaches the next face. The resulting mean is 0.07921
erg cm⁻³. Even allowing any angular distribution of that outward
power gives 0.07520–0.08935 erg cm⁻³ with those inward rays.
These are conditional calculations. No intensity or flux in the
coupled solver was replaced.

The [coupled experiment](matching/README.md) shares the face power
with the outward rays during each residual evaluation. A matched
backward Euler control separates the spatial change from the time
integrator. Applying a correction only at the last moment face can
produce a discontinuity as that face moves. Distributing it with
the existing transition weights passes the opacity crossing test.
Neither trial has been adopted in production.

## Live comparison

Steps [617–644](solver.csv) had six more solver rejections and
advanced 47,529 s in [782 wall seconds](cost.csv). The [saved
means](through644.csv) still agree. The stage analysis above
only identifies the cause at 595. The public viewer's review now
flags the radiation issue for this run's provenance. All 65 run
identities and replay attachments were checked on the replacement
viewer. The 676 binary profiles served through the public route
at verification matched the local 35,963,200 bytes exactly.
The SHA-256 digest of the step 595 profile was
`254408f3cd748b2883448a1a7caa0f60280a1a2c2f9e60db8d9a36b1117a279f`.

## Reproduction

Follow the [Run 63 environment](../../../README.md) and
[previous setup](../README.md) through 616. Use the unmodified
solver S at `7dafa1ed`. The observer verifies the archived source
before attaching logging to two methods in a fresh process.
Old angular matrices are native-endian column-major Float64
files for this machine. Only diagnostic storage is written there.
Retain them alongside the full `faces.csv` for independent replay.

```bash
set -eo pipefail
p=docs/verification/z19-ion-secant/newton/infrared
v="$p/faces"
b="$OUT/through616"
m="$OUT/through644"
f="$OUT/faces595"
python3 -B test/test_cloud_ir_chords.py
python3 -B scripts/cloud_prefix.py "$Y" 644 "$m" --extend
cat "$b/prefix.sha256" "$v/extension.sha256" | cmp - "$m/prefix.sha256"
python3 -B scripts/cloud_cost.py "$m" 616 644 | cmp - "$v/cost.csv"
awk -F, 'NR==1||$1>=617' "$m/solver.csv" | cmp - "$v/solver.csv"
python3 -B test/check_ir_transition.py "$Y" "$m" 617 644 28 | cmp - "$v/through644.csv"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S" \
  scripts/cloud_ir_faces.jl "$TABLES" "$Y" "$b/prefix.sha256" "$f" 595 1 2 4 8
python3 -B test/check_cloud_ir_faces.py "$Y" "$b" "$f" "$p/guard" "$f"
python3 -B scripts/cloud_ir_chords.py "$f" 28 0,8,32,128 2 5 | cmp - "$v/angles.csv"
awk -F, 'NR==1||($7>=27 && $7<=29)' "$f/faces.csv" | cmp - "$v/transition.csv"
for name in budget matched ends radiation resolution; do
  cmp "$f/$name.csv" "$v/$name.csv"
done
(cd "$f" && shasum -a 256 faces.csv old-*.bin) | cmp - "$v/raw.sha256"
```

Use the same floating-point environment and filename ordering
for byte comparisons. Timing and allocated bytes in
[substeps](substeps.csv) vary. The solver's ordinary exact restart
check is required on the single interval. On the finer intervals
compare both words of the final clock and report the physical
state differences.
