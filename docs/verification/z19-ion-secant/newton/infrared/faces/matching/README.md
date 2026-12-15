# Sharing the infrared flux between moments and rays

The [trial through the clock of 741](through741/README.md)
reduces GMRES work by 70% over that interval. The exact clock
comparison itself shortens the final 18 steps. The new local
radiation energy differs by a factor of 25.75 in shell 28.

The [angular pressure study](pressure/README.md) tests these
solutions at finer angular resolution. Smooth sources in opaque
gas can give inaccurate pressure even when the escaping power
agrees closely. The alternative source fits remain offline.

**The transport discretization changes the result at fixed time
integration.** At the clock of Run 63 step 595, matching the outward
illumination to the coupled power removes the shell 28 violation in
this test. The [original inconsistency](../README.md) survives a
switch to backward Euler alone. These are offline sensitivity tests.
The original solution and production solver are unchanged.

## Starting before the retries

The [longer experiment](early/sequence.csv) begins at the archived
580 checkpoint, switching only the spatial infrared coupling.
Each step chooses its own duration. Only the final step is capped
below its proposal to land on the exact two-part clock of archived
599. That last duration is 24,922 s. The freely chosen proposal
was 243,574 s. The interval spans 6,778,222.849 simulated seconds.

| Work including retries except where noted | [Run 63](early/baseline.csv) | [Distributed](early/sequence.csv) |
|---|---:|---:|
| Accepted TR-BDF2 steps | 19 | 16 |
| BE steps | 0 | 0 |
| Solver rejections | 5 | 0 |
| Error rejections | 5 | 5 |
| Accepted Newton iterations | 225 | 193 |
| GMRES iterations | 2,947 | 2,081 |
| H₂ transfers | 152 | 111 |
| Escaped H₂ energy (erg) | 1.296188 × 10⁴³ | 1.296183 × 10⁴³ |
| Sum of absolute energy imbalances / escaped H₂ energy | 2.290 × 10⁻⁷ | 2.211 × 10⁻⁷ |

The first replay step uses a cold line cache. Run 63 reuses
one transfer there. [Replay timing](early/cost.csv) totals 1,214
wall seconds including 372 s of compilation and a 6.47 GB peak
resident size. The original steps took 1,140 s with warm code.
Use the 29.4% reduction in linear iterations as evidence about
work. A timing comparison requires matching cache and machine load.

Across 42 [completed stages](early/coupling.csv) in 100 shells
both power inequalities hold. All 161,600 directional means in
the [16 saved states](early/states.csv) agree with the independent
integration within 5.05 × 10⁻¹⁴ on the scale defined below. The
maximum power ratio anywhere is 0.999801 rounded up. All stages
remain angularly positive, including those later rejected for time
error. At the [common endpoint](early/changes.csv), the energy in
shell 28 changes from 0.0007502 to 0.080346 erg cm⁻³, the maximum
temperature change is 40.65 K (0.90%) in shell 27 and the largest
relative density change is 0.134% in shell 26. Shell 28's H₂
fraction falls by 0.00305 relative to the original value of 0.89233.

This comparison shows sensitivity to the transport discretization.
The original history at 580 and the assumed angular shape both
remain sources of uncertainty. Independently refine time, radial
spacing and angular resolution before adopting the change. The
cloud needs a fresh trajectory with verified initial data.

## Same time integration, different transport

Both experiments begin with the same archived state at 594.
The [control](control/sequence.csv) selects the original backward
Euler branch and caps proposals at one quarter of the archived
duration. The distributed trial takes that branch after normal
rejections. The four accepted durations are identical at
27,334.70211986419 s. Their four two-part clocks also agree exactly.
All changes here include the response of the coupled gas and radiation.

| Shell 28 at the common time | Infrared energy (erg cm⁻³) | Outer F₁ (erg cm⁻² s⁻¹) | Net lab power / annular limit | Net lab power / continuous limit |
|---|---:|---:|---:|---:|
| [Archived TR-BDF2](../budget.csv), record 5 | 0.002331 | 1.5572 × 10⁹ | 1.853 | 1.227 |
| [Original BE](control/states.csv) | 0.002347 | 1.5571 × 10⁹ | 1.853 | 1.227 |
| [Distributed BE](window/states.csv) | 0.079981 | 6.8196 × 10⁸ | 0.799 | 0.526 |

F₁ is the saved group flux. The bounds use the lab power including
advection and work. The [original BE stages](control/coupling.csv)
violate both bounds in shell 28 at all four endpoints even though
all directional intensities are positive. [Comparing BE to BE](control/transport.csv),
the maximum absolute temperature change is 7.54 K in shell 27,
the maximum absolute change of the H₂ fraction is 0.00162 in
shell 28, and the maximum relative density change is 3.05 × 10⁻⁶
in shell 29. Agreement of the gas alone could miss a factor of
34 in the local radiation energy.

## What happens when switching at 594

The [coupled replay](window/sequence.csv) reaches the original
two-part clock of 595. It starts from 594 with the original angular
history and a 109,338.808 s cap to land on the comparison clock.
The first three trapezoidal solves all pass the scalar power bounds.
In the [angular audit](window/coupling.csv) the corresponding
endpoint extrapolations have 479, 399 and 343 negative directional
intensities. For example, in shell 30, annulus 1, the old outward
intensity is 0.31420 and the first corrected stage intensity is
0.10895. Twice the latter minus the former gives −0.09630 erg cm⁻³.
The stored mean would be unphysical. Titan rejects those trials
and takes the existing backward Euler (BE) fallback at a quarter
of the duration. The two recorded halvings omit the unsuccessful
TR trial immediately before BE on that same duration. The next
three steps also use BE. [Single-face matching](single/coupling.csv)
has the same initial positivity problem.

Across the four [accepted states](window/states.csv), independently
reintegrating all 40,400 directional means in total intensities
reproduces the stored histories within 1.32 × 10⁻¹⁴, normalized to
the larger of the saved intensity and the bath. The audit checks
the closure decision independently even on rejected stages. Its
10⁻¹² threshold allows for multiple sums over the 100 annuli in
Float64. It is an offline consistency test only. In all seven
stages the power discrepancy after the scalar iteration is below
1.1 × 10⁻¹⁷ on the face area times inner mean intensity scale.
No shell violates either necessary outward power bound.

The [difference from the archived solution](window/changes.csv)
includes changes to both time integration and spatial transport.
The largest temperature change is 7.69 K in shell 27 and the
largest relative density change is 3.19 × 10⁻⁵ in shell 26.
The chemistry columns 2 and 6 correspond to H₂ and HD.
The [radiation residuals](window/radiation.csv) still show large
unscaled defects in group 2 in the hot core. See the separate
[conditioning checks](../../../../conditioning/README.md).
Passing the power bounds does not establish transport accuracy.

The [first step](window/cost.csv) includes 377 s of compilation.
Subsequent steps took 12.9–14.6 s on one thread. Peak process
memory was 6.89 GB. The extra angular pass and its temporary
arrays need profiling before adoption.

## Method

Both experiments retain the continuum coefficients, chemical and
line sources, work terms, integration scheme, convergence tests
and original angular positivity check. They run only in a fresh
diagnostic process. The [original replay](../README.md) is the
comparison for step 595. No archived state was patched or replaced.

Consider a face with incoming hemispheric power B, outgoing
hemispheric power A and coupled lab power P, all divided by c.
The outward sweep includes corrections reaching this face from
below. With a fraction m of the power mismatch to be transferred,
multiply the outward intensity by

```text
g = 1 + m [P − (A − B)] / A.
```

This assumes a common multiplier for all incident outward directions.
It preserves their relative weights while enforcing the requested
net power for m = 1. It does not constrain B. This choice of
angular shape needs further verification. Nonpositive illumination,
a vacuum hemisphere and negative gains require special attention
before any production use. We audit them explicitly in the
recorded cases. No intensity floor was applied.

* **Single face** uses m = 1 at the outermost pure moment face and
  zero elsewhere.
* **Distributed** uses m = 1 − w at every face, where w is the existing
  ray weight in the flux residual. This interpolates between full
  matching where moments set the flux and no matching where the
  coupled equation already enforces the ray power. The interpolation
  is a numerical choice. It introduces no new optical depth thresholds.
  The last pure moment face is still reported as a diagnostic.

An incoming change δI on a chord of length L adds δI exp(−aL)
to the exit and δI (1−exp(−aL))/(aL) to the mean. Here a includes
the inverse time length. These are homogeneous solutions of the
same stage equation. The extra pass starts with the existing sweep,
accumulates the increments across shells, and updates the angular
pressure K/J. The change in illumination must enter the shared
streaming correction **only once**. In shell k the outer residual
uses its own emerging power. At the inner face add the power
increment already received by shell k to the ray power before
subtracting lab power. This makes the net energy exchange between
adjacent shells conservative.

P includes pressure work. The updated K/J depends on g. A scalar
fixed point uses the affine response of K and J to the illumination
change. The feedback enters with a factor of velocity divided by c.
We used eight passes in this slow-flow experiment, allowing even
a contraction of 0.01 per iteration to reduce the initial error by
10⁻¹⁶. The actual discrepancy is checked against the full recorded
lab power. This is not a contraction proof for other flows. The
Newton products include this response. The existing band
preconditioner freezes nonlocal radiation derivatives.

## Moving between shells

[Prescribed-medium checks](tests.txt) use a unit incident bath
and compare both sides of the existing upper transition depth.
A prescribed power perturbation enters on the first interior
face. The uncertainty in the second shell depth is ±h. With
h = 10⁻⁹ the single-face rule still produces a discontinuity of
0.00369 in K/J and 0.0665 in the stored outward intensity.
The distributed changes are 2.80 × 10⁻¹² and 6.20 × 10⁻¹¹.
Both methods conserve energy in this example. Conservation alone
does not prevent a discontinuity. The test also checks the
equilibrium bath, signed changes through a single illuminated
annulus, opaque limits, work consistency and Newton derivatives
against centred differences.

## Reproduction

Use the [Run 63 environment](../../../../README.md),
the solver S at `7dafa1ed`, and the verified [through616
prefix](../../README.md#reproduction). Use fresh directories.
The scripts check active source files against the archived
ones before installing observers or changing a method. Changes
end with the Julia process. Trial checkpoint names count the
accepted steps of each replay. Compare clocks, never filenames.

```bash
set -eo pipefail
p=docs/verification/z19-ion-secant/newton/infrared/faces/matching
pin="$OUT/through616/prefix.sha256"
w="$OUT/distributed595"
bc="$OUT/original-be595"
l="$OUT/distributed580-599"
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S")
python3 -B test/test_cloud_ir_chords.py
"${j[@]}" test/test_cloud_ir_match.jl "$Y"
run_ir() {
    local dir="$1" step="$2" bins="$3"
    shift 3
    "${j[@]}" scripts/cloud_ir_faces.jl "$@" "$TABLES" "$Y" "$pin" "$dir" "$step" "$bins"
}
run_ir "$w" 595 1 --distributed
python3 -B test/check_cloud_ir_window.py "$Y" "$pin" "$w" 595 "$w/check"
run_ir "$bc" 595 4 --be-control
python3 -B test/check_cloud_ir_window.py "$Y" "$pin" "$bc" 595 "$bc/check" --be-control "$w"
run_ir "$l" 599 1 --distributed --start=580
python3 -B test/check_cloud_ir_window.py "$Y" "$pin" "$l" 599 "$l/check" 580
python3 -B scripts/cloud_cost.py "$OUT/through616" 580 599 | cmp - "$p/early/baseline.csv"
for key in coupling states changes; do cmp "$l/check/$key.csv" "$p/early/$key.csv"; done
awk -F, 'NR>1 {for (i=9;i<=14;i++) work[i]+=$i
    abs+=sqrt($19*$19); loss+=$20}
    END {for(i=9;i<=14;i++) print i,work[i];print loss,abs/loss}' "$l/sequence.csv"
awk -F, '$1>580 && $1<=599 {abs+=sqrt($5*$5);loss+=$7}
    END {print loss,abs/loss}' "$OUT/through616/conservation.csv"
```

The [single-face pilot](single/link.csv) was made at `9fb9f457`
with `--match` in place of `--distributed`. Its original harness
stopped at BE fallback after logging the first four stages.
To inspect those records use `python3 -B scripts/cloud_ir_link.py
PILOT_DIRECTORY` in the verification checkout. The distributed
preflight stopped at the same condition. After enabling BE
accounting in the harness, the first four distributed link records,
400 face records and four input histories matched it byte for byte.

For each completed replay the compact files include the face
neighbourhood, all accepted states' summary statistics and hashes
of the complete face trace, old angular matrices and HDF5 files.
Hashes identify the original local files. Repeat runs should
compare datasets, clocks, counts and physics, excluding timing and
container metadata. None is a continuation of the public run.

## Refinement protocol

The [32 clock targets](halves/README.md) test time refinement
across the full interval through 599. A [restart experiment](through741/restart/README.md)
also resolves the last 1.584 s before the comparison time of 741.

Use the verified [coarse schedule](early/sequence.csv) to prescribe
only clock targets, including the midpoint of **every** accepted
interval. The original controller may take additional steps.
The check requires both clock parts at every target, reconstructs
the histories on both trajectories and pairs their common states
before calculating differences. A second independent replay has
only the final clock of 741 as its target. Use the [through759
prefix](../../cliff/README.md#reproduction) for that comparison.

```bash
"${j[@]}" test/test_cloud_ir_schedule.jl
half="$OUT/halves"
cmp "$l/sequence.csv" "$p/early/sequence.csv"
run_ir "$half" 599 2 --distributed --start=580 --schedule="$l/sequence.csv"
python3 -B test/check_cloud_ir_window.py "$Y" "$pin" "$half" 599 "$half/check" 580 --halves-of "$l"
longer="$OUT/distributed580-741"
pin="$OUT/through759/prefix.sha256"
run_ir "$longer" 741 1 --distributed --start=580
python3 -B test/check_cloud_ir_window.py "$Y" "$pin" "$longer" 741 "$longer/check" 580
python3 -B scripts/cloud_cost.py "$OUT/through759" 580 741 > "$longer/check/baseline.csv"
```
