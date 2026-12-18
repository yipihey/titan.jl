# Infrared transport on the independent Run 100 cloud

**The two-sided correction greatly reduces sensitivity to the timestep
but leaves a larger disagreement between transport methods.** Keep
the production runs on the existing method. The remaining difference
calls for a transport benchmark through the opaque to transparent
transition, with an independently known flux. Smaller time errors
alone cannot establish which flux is physically correct.

[Interval flux comparisons](flux.csv) · [Gas and radiation differences](profiles.csv) ·
[Work and energy](work.csv) · [Integrated angular histories](angular.csv) ·
[Stage checks](beams.csv) · [Preconditioner builds](builds.csv) ·
[Reciprocity tests](reciprocity.txt) · [Replay archive](joint.tar.xz) ·
[Checksums](inputs.sha256)

## Which part changes?

Start at [Run 100 step 1021](../README.md). Retain the incoming
54.5 K field, the stored angular history, all gas equations, H₂ line
transfer and time tolerances. Use the experimental [two-sided
correction](../../../continuum-work/face/interface/README.md)
and [IR and LW preconditioner](../../../continuum-work/face/interface/paths/factor/README.md).
The correction changes incoming intensities on opposite sides of a gas
face during transport. This replaces the production outward gain and
subsequent shell correction. The preconditioner changes the approximate
linear solve. This combined comparison cannot attribute cost to one
change. The 170 recorded preconditioner builds used 33 IR columns in
addition to the LW response.

The independent collapse and the experimental continuations begin
the comparison with identical states. All reach the same three
original endpoint clocks, including the low words. Each accumulates
its own history. On the coarse experimental schedule the proposed
step after 1023 was 4602.45 s, shorter than the 4965.71 s interval.
The final 363.26 s step reaches the original end time. It contributes
to every integrated quantity and work count. No rejection occurred.
The two finer schedules have equal subdivisions of each interval.
The half-step restart reproduces the last checkpoint with a fresh
workspace.

The table gives the **largest absolute change over internal faces in
mean net IR flux** when halving the timestep from two subdivisions
to four. Values are in erg cm⁻² s⁻¹ in the fixed frame and include
advection and pressure work. The last row integrates all stages
over 13,523.56 s with their TR-BDF2 weights.

| Interval ending at | Production | Face | Two-sided | Face |
|---|---:|---:|---:|---:|
| 1022 | 71,416 | 33 | 348.93 | 39 |
| 1023 | 68,312 | 33 | 312.95 | 39 |
| 1024 | 62,969 | 33 | 18.55 | 47 |
| Whole interval | 67,308 | 33 | 18.32 | 33 |

The first two experimental differences have opposite signs at face
39. Their cancellation helps explain the small whole-interval result.
On the quarter schedule the two methods differ by 845,626, 847,107
and 861,538 at face 33 in successive intervals. Their overall difference
there is 851,949, about 0.135% of the production flux. It persists
after the first interval. It remains possible that changing the
transport method at the initial checkpoint has a longer transient.

On the quarter schedule the largest simultaneous differences in T,
velocity and H₂ fraction across the 12 endpoints are 0.000420 K,
0.000225 cm s⁻¹ and 2.31 × 10⁻⁷. Mass gain inside 3.140 R☉ differs
by less than 10⁻¹⁸ M☉. These are short-window sensitivities on
one spatial mesh. Angular resolution and larger accumulated effects
remain open.

In [flux.csv](flux.csv) endpoint 0 denotes the entire interval,
other endpoints denote the interval ending there. Changes use second
minus first. The switch compares experimental minus production.
Face 1 is the origin. In [profiles.csv](profiles.csv) index 1
is the first shell for zone quantities and the origin for face
quantities. The step labels refer to the corresponding control sample.

## Independent checks on the matched radiation field

At all 44 accepted stage evaluations, rebuilding the stage reproduces
the saved two-word history. A separate pass inserts each signed jump
directly into the incident intensity, follows the ray through its
turning point and sums the entering and leaving powers. It uses the
same segment physics but bypasses the response matrix and its
homogeneous mean update. No entering intensity, exit intensity or
directional mean was negative. This does not guarantee positivity
in a different flow or between the samples.

* Relative to background plus absolute contrast, the largest change
  in a half-chord mean is 7.09 × 10⁻¹⁶.
* The largest difference in power divided by c is 3.01 × 10⁻¹⁵ in
  units of projected area times the larger adjacent energy density
  or background. The predicted IR flux in [faces.csv](joint/faces.csv)
  excludes the local jump b. Adding c b/4 yields the corrected angular
  power per area, since the projected disk covers a quarter of the
  sphere area. At face 33 the remaining difference from the transported
  net flux is at most 5.97 × 10⁻⁷ erg cm⁻² s⁻¹.
* Independent 90-digit integration of half-chord means over the
  43 accepted endpoints across both methods gives a maximum
  relative discrepancy of 3.58 × 10⁻¹² from the scalar energy.

## Stable response in the transparent limit

For one ray let i and j be two crossed faces, i ≤ j. Let τ be the
optical depth from the tangent to i and d the optical depth from i
to j. Include the implicit time extinction 1/(c θ Δt) in both
depths. A unit jump at i contributes a direct outward change and
an opposite change that first travels inward and returns through
the tangent. The net contribution at j is

    projected annulus area × exp(−d) × (1 − exp(−2τ)).

A unit jump at j gives the same net response at i. Sum over common
rays. Evaluate the final factor with `-expm1(-2τ)` to retain small
depths. This also fills both matrix triangles with identical values.
The rectangular version covers all output faces for selected inputs.

In the [prescribed tests](reciprocity.txt), at depth scale 2⁻⁷⁰,
the original subtraction loses the entire response. The new result
differs from 192-bit direct propagation by at most 2.13 × 10⁻¹⁶
relative to the largest entry. Tests include nonconsecutive faces,
one and three rings, high extinction and automatic derivatives.
At all 44 actual stages the worst matrix entry change divided by
its input disk area is 2.33 × 10⁻¹⁶ or less. The symmetric matrix
scaled by the inverse square roots of the disk areas is positive
definite here, with condition number below 6.

Repeat the angular pressure iteration with this symmetric response
at the saved stage states. The original calculation first reproduces
all jumps and rays. With the new response the largest scaled change
in either directional mean is 2.90 × 10⁻¹⁸. Every predicted face power
is unchanged in Float64. Thus the transparent limit matters for
robustness but cannot explain the large flux change here.
The coupled trajectories above used the original matrix assembly.
The reciprocal calculation is tested on fixed states only.

## Cost and limitations

| Subdivisions requested | Accepted steps | Newton | GMRES | H₂ transfers | Wall s excluding compilation |
|---|---:|---:|---:|---:|---:|
| 1 | 3 → 4 | 43 → 53 | 198 → 254 | 16 → 21 | 108 → 142 |
| 2 | 6 → 6 | 58 → 56 | 250 → 279 | 31 → 31 | 165 → 169 |
| 4 | 12 → 12 | 96 → 96 | 422 → 409 | 61 → 61 | 300 → 302 |

Each pair gives production then experimental work. These are single
samples on a shared machine. Peak RSS reached 3.48 GB. The initial
IR transient in shell 32 sets the [time error](joint/controller.csv)
on the first half step and the first two quarter steps. H⁺ or T
in shell 19 controls the other 19 steps. The [net flux at the
edge](joint/totals.csv) stays outward in all 264 band samples.

The [energy imbalance](joint/energy.csv) remains sensitive to the
number of steps. Summing absolute imbalances after widening gas
storage gives 2.20, 2.82 and 5.69 × 10³⁵ erg in the three trials.
The production quarter schedule gives 5.55 × 10³⁵ erg. This
experiment offers no clear cost or energy advantage. The prior
[light arrival tests](../../../continuum-work/face/interface/README.md)
also identify errors that the present steady and interval averages
cannot rule out.

## Reproduce

Use Bash, Python 3.12 with assertions and the HDF5 command line tools.
The parent contains the original solver replays, including all TR
states. The next directory up contains the independent cloud inputs
and managed interval. Extract both into temporary storage. The script
verifies both histories, the restart, every controller maximum, angular
power and the matched clocks. It also checks the published control
against the original eight tables.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/interface
w=$(mktemp -d)
for k in "$d" "$d/.." "$d/../.."; do (cd "$k" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$d/../../inputs.tar.xz" -C "$w" data/start
tar -xJf "$d/../refinement.tar.xz" -C "$w"
mkdir "$w/joint"
tar -xJf "$d/joint.tar.xz" -C "$w/joint"
r="$w/data/start"
python3 -B test/check_joint_accretion.py "$r" "$w" "$w/joint" "$w/check"
for x in "$w/check/control/"*.csv; do cmp "$x" "$d/../${x##*/}"; done
for x in "$w/check/"*.csv "$w/check/joint/"*.csv; do cmp "$x" "$d/${x#"$w/check/"}"; done
```

To repeat the coupled experiment use the [same Julia 1.12.6 environment,
checkout H and v1 tables LIT](../../README.md#reproduction). These
commands load the production solver at
`d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb`. The experimental interface
and the joint factor are installed only in the requested processes.
The control retains its original code. Timings and memory can differ.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
j=(julia --project="$H" --startup-file=no --compiled-modules=existing -t1)
e="$w/fresh"
mkdir "$e" "$e/control"
"${j[@]}" -O1 test/test_ir_reciprocal.jl
"${j[@]}" test/refine_accretion.jl --joint "$LIT" "$r" "$e" 1021 1024 4
"${j[@]}" test/refine_accretion.jl --joint "$LIT" "$r" "$e" 1021 1024 1 2
"${j[@]}" -O1 test/hot_background.jl --window "$LIT" "$r" "$w" "$e/control/surface.csv" 1021 1024
for k in surface bands faces; do cmp "$w/$k.csv" "$e/control/$k.csv"; done
"${j[@]}" -O1 test/joint_surface.jl "$LIT" "$r" "$e" "$e/surface.csv" 1021 1024
"${j[@]}" -O1 test/precision_storage.jl --partitions "$LIT" "$r" "$e" "$e/wide" 1021
python3 -B test/check_joint_accretion.py "$r" "$w" "$e" "$e/audit"
for p in 1 2 4; do
    for file in "$w/joint/$p/"*.h5; do
        h5diff -q "$file" "$e/$p/${file##*/}"
    done
done
for k in surface bands faces beams; do cmp "$w/joint/$k.csv" "$e/$k.csv"; done
```
