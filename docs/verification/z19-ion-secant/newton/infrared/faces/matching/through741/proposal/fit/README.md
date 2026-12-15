# Does preserving the spatial variation of the old light improve transport?

Compare three representations of the same stored mean intensity on each
half chord. The numerical experiment uses the [Run 63 proposal](../README.md),
its 100-shell fixed grid and identical initial angular history. All trials
start from distributed local step 595. A change of representation here tests
a numerical method on an existing state. These independent trials cannot
be appended to the archived trajectory as the flagship result.

The [independent light travel test](bath/README.md) starts at the
uniform background in step zero. All three methods misplace the
first signal in time, even when they later agree on integrated escape.

## What changes

The control inserts the old mean as a constant along the segment. The
[previous Run 57 study](../../../../../../../../z19-density/surface/later/trace/window/angular/reconstruction/README.md)
derives the other two methods. Both reconstruct the incoming value from
the stored mean, the opacity and a coefficient of the spatial profile.
The one-segment method (`shape`) uses local steady emission subject to
a nonnegative reconstructed incident intensity. The two-segment method
(`fit`) estimates a common time derivative from two adjacent means and
their coefficients. It constrains the two ends of the old profile to be
nonnegative when the old total mean is nonnegative. The present emissivity
in the transfer equation stays unchanged. The [parent balanced test](../README.md#what-changes-on-a-ray)
used the current incident beam directly to infer the old variation. That
is a different reconstruction.

The distributed correction changes the current outgoing illumination.
For either profile the old reconstruction is independent of that new
illumination. The extra intensity obeys the original homogeneous
attenuation equation. Record the exits in the same sweep that computes
the means. Propagate the correction through all faces with the original
pressure work, angular positivity checks and two-way H₂ coupling.
The fit can encounter an old discontinuity where the outgoing beam was
rescaled. Its assumption of a common derivative there needs testing.

## Driven wave with an analytic answer

Use the [travelling wave](../README.md#a-moving-signal) and the same
length, time and attenuation units. The [table](wave.csv) reports
integrated absolute error divided by integrated exact intensity, both
weighted by path length. The peak column is the largest absolute error
in a cell average. In the graded test normalize the span between the
outer radii of shells 29 and 53 to unit length. Split each of those
24 intervals equally at successive refinements. This uses actual
radial spacing in a slab. It omits spherical curvature and angular
quadrature.

| Grid | Cells | Steps | Constant | One segment | Two segments |
|---|---:|---:|---:|---:|---:|
| Uniform | 8 | 8 | 6.692% | 5.773% | 2.150% |
| Uniform | 128 | 128 | 0.592% | 0.530% | 0.0119% |
| Uniform | 128 | 512 | 0.890% | 0.795% | 0.0242% |
| Graded | 24 | 8 | 3.950% | 2.996% | 1.147% |
| Graded | 384 | 128 | 0.357% | 0.263% | 0.00739% |
| Graded | 384 | 512 | 0.560% | 0.423% | 0.0135% |

For `fit` the first segment assumes the stage boundary value is also
the old incident intensity. This is exact for a constant exterior bath.
The column of results labelled `fit_old_boundary` repeats the varying
boundary experiment using its actual old value for TR and the extrapolated
boundary history for BDF. The improvement survives this change. Both fits
approach second order as space and time are refined together on this
smooth problem. Taking more steps on a fixed mesh can increase error.

## Coupled cloud results

The largest relative difference in group 1 energy between successive
resolutions decreases for both new methods. Each entry gives the
maximum absolute change divided by the local coarser energy, with
the shell number in parentheses.

| Equal steps | [Constant](../changes.csv) | [One segment](shape/changes.csv) | [Two segments](fit/changes.csv) |
|---|---:|---:|---:|
| 1 vs 2 | 0.05820% (54) | 0.02411% (56) | 0.02784% (56) |
| 2 vs 4 | 0.11460% (53) | 0.01425% (55) | 0.01631% (55) |
| 4 vs 8 | 0.21585% (53) | 0.00687% (57) | 0.00619% (28) |

In shell 53 the eight-step energy changes from an initial
5.16141 × 10⁻⁷ erg cm⁻³ to 5.16167, 5.13826 or 5.13805 in the
same units of 10⁻⁷ erg cm⁻³ for constant, shape or fit. Both
[one](shape/budget.csv) and [two](fit/budget.csv) segments
recover a net decrease. The largest temperature change on the final
refinement is 0.0295 and 0.0314 K respectively in shell 27.

**The transition shows a different trend.** In shell 28 the absolute
differences in E₁ for [one segment](shape/summary.csv) shrink by
roughly four at each refinement. For [two segments](fit/summary.csv)
they grow from 2.18 × 10⁻⁸ to 2.21 × 10⁻⁶ and 4.97 × 10⁻⁶
erg cm⁻³. The corresponding two-segment face flux changes by 35,721,
36,151 and 61,141 erg cm⁻² s⁻¹. An improving maximum over all shells
can hide deterioration here. At eight steps the [differences](differences.csv)
from the control in total escaped H₂ line energy are below 7 × 10⁻¹⁰
relative for both reconstructions.

### What determines the escaping infrared power?

The [surface integral](surface.csv) uses the lab-frame group 1
luminosity with the same positive outward convention and TR-BDF2
weights as the shell energy budgets. Over the eight steps the
net infrared energy crossing the surface falls from 3.21148 × 10³⁹
erg in the control to 2.71102 × 10³⁹ erg with two segments. This
15.6% change accounts for nearly the full change in total boundary
work. The one-segment result differs from the control by less than
3 × 10⁻⁷ relative. The discrepancy persists across all four schedules.

Light takes at least 2.037 × 10⁹ s to cross any of the outermost
half chords, compared to 243,574 s available. Even radiation at
the inner edge of the outermost shell cannot yet reach the surface.
Use the same old means and hold the gas at the first TR evaluation
of the eight-step control. An [independent calculation](../../../../../../../../../../test/check_ir_escape.py)
integrates the retarded signal exactly in time for each reconstructed
initial profile. Use f = c Δt/L < 1 and denote the old exit by R(1).
At time t the signal comes from fractional position 1 − ct/L. It
is attenuated on the remaining path and gains the local emission.
Its average over the interval is

    R(1) + (Q − B) f v(x f).

Here B denotes the profile coefficient above. For a constant profile
B = xM. Subtract the incident bath before accumulating projected area
times mean excess intensity times c Δt. Use 70 decimal digits because
the excess on many rays is tiny compared to the bath. The [annuli](rings.csv)
numbered 51–54 alone contribute 55.0% of the signed difference between
the two-segment and constant predictions. The predicted energy for
each representation agrees with its own coupled value within
1.6 × 10⁻⁵ relative across the schedules.

This comparison isolates an ambiguity in the initial spatial
distribution at a distant boundary. All three histories have exactly
the same stored means at the start. The exit value is not determined
by them uniquely. The calculation cannot select the correct physical
luminosity by time refinement alone. Resolve this by starting with
a known intensity distribution and following it continuously. Check
spatial refinement and light travel times before using the distant
luminosity to interpret events at the centre.

### Cost, conservation and restart

Both trials accepted all 15 steps with no retries. All 60 stages
satisfied both power bounds, with peak ratios below 0.999413.
The largest angular reconstruction error was 9.12 × 10⁻¹⁵ or less.
[Shape](shape/coupling.csv) used the zero-incident bound on 756
segments per stage. [Fit](fit/coupling.csv) used it on 64–90 and
the zero-exit bound on 157. All old total history means were positive.
Signed BDF profiles remain a separate issue.

The [checkpoint comparisons](storage.csv) cover both clock words
at each shared time. The largest relative scalar versus angular
energy gap stays below 2.68 × 10⁻⁷ across the three methods. The
[one-segment](shape/ledger.csv) and [two-segment](fit/ledger.csv)
sums of absolute step imbalances are below 5.39 × 10⁻⁷ of escaping
H₂ energy. The absolute mass discrepancy stays below 6.15 × 10⁻⁷
of imposed inflow. Large unscaled continuum residuals remain in
the [hot core](../../../../../../../conditioning/README.md).
For example, the [full fit step](fit/radiation.csv) peaks in
shell 2 with group 2 dominant. Its gross integrated residual is
4.54 × 10⁶ times the stored shell radiation energy.

| Method | Total Newton | Total GMRES | 14 warm steps (s) | Warm allocations (GB) | Peak RSS (GB) |
|---|---:|---:|---:|---:|---:|
| Constant | 150 | 1046 | 445 | 3.49 | 6.57 |
| Shape | 150 | 1035 | 465 | 3.57 | 6.61 |
| Fit | 150 | 1036 | 461 | 3.57 | 6.47 |

The two new cold steps took 398 and 396 s, including 357 and 355 s
of compilation respectively. Warm allocations are cumulative. The
timings used single-threaded processes under varying concurrent load.
There is no demonstrated solver speedup here.

A [fresh process](restart.csv) started at the two-segment
halfway checkpoint 596. It reproduced the second step across
the last archived clock, including all checkpoint datasets, the
two binary stage inputs and trace values for each face and link.
Stage and goal numbering are local. A sixth H₂ transfer replaced
one cache reuse. This restart uses the same experimental driver.
The raw checkpoint alone does not select the history algorithm.

## Independent checks

The independent integral works in total intensity units. For segment length
L use x = χL, y = L/h, a = x + y and Q = qL including the background
contribution to emissivity. Let w and v denote the exponential and ramp
averages in the Run 57 derivation. Reconstruct R(u) = A exp(−xu) +
B (1 − exp(−xu))/x, with u the fractional distance and M its stored mean.
The source contribution to the output is

    g = exp(−x) w(y)
    D = A g + B [w(a) − g]/x
    exit = Q w(a) + y D
    mean = Q v(a) + (y/a) (M − D).

For zero or small x, evaluate the bracket divided by x as
[x (w(x) − v(x)) + exp(−x) y v(y)]/a. Incoming illumination adds
its transmitted and path-averaged portions separately. Apply measured
gains directly to the entering beam at each interface. Repeat the
[stage and history checks](../README.md#time-and-angular-resolution)
including their 10⁻¹² agreement requirement. For the necessary power
bounds, integrate the reconstructed sources on each native chord and
use the largest endpoint source for the continuous upper bound. The
profile is monotone. This check does not establish angular convergence.

The fitted profile can reach a zero exit. A direct evaluation in shell
83 subtracted two nearly equal values and gave a spurious negative
minimum source of −5.55 × 10⁻³⁴. Evaluate both endpoints as multiples
of the distance to the corresponding zero-intensity limit. This keeps
zero exact and preserves the original rejection of negative effective
sources. The check covers this shell in a separate regression test.
`incident_limited` and `exit_limited` count cases in which the
reconstruction changed B to satisfy an endpoint constraint. One
stage contains 10,100 directed half segments. These bounds act on the
reconstructed old profile. The physical endpoint still has to pass
the original positivity test.

## Reproduction

Follow the [parent setup](../README.md#reproduction), including its
unchanged control trajectory, the through759 manifest, the local 595
parent and solver project S at `7dafa1ed`. Use separate fresh processes,
one Julia thread and one BLAS thread per run. The paths below use
sequential execution. The cost columns depend on system load and first
compilation. Compare physical data separately from timings.

```bash
set -eo pipefail
dest=docs/verification/z19-ion-secant/newton/infrared/faces/matching/through741/proposal/fit
fit="$OUT/ir-fit"
shape="$OUT/ir-shape"
cold="$OUT/ir-fit-cold"
python3 -B test/check_ir_profile_wave.py "$pr/bins-1/faces.csv" "$OUT/wave.csv"
cmp "$OUT/wave.csv" "$dest/wave.csv"
for kind in shape fit; do
    a="$OUT/ir-$kind"
    "${j[@]}" scripts/cloud_ir_faces.jl --distributed --history="$kind" --start=595 \
        --proposal="$longer" "$TABLES" "$Y" "$pin" "$a" 759 1 2 4 8
    python3 -B test/check_ir_proposal.py --history="$kind" "$Y" "$pin" "$longer" "$a" "$a/check" 1 2 4 8
    python3 -B test/check_ir_mass.py "$Y" "$longer" "$a" - 595 1 2 4 8
    "${j[@]}" test/check_trial_energy.jl --proposal "$TABLES" "$Y" "$longer" "$a" 595 1 2 4 8 > "$a/components.csv"
    python3 -B test/check_trial_energy.py "$a"
    for name in summary changes coupling sequence radiation states budget; do
        cmp "$a/check/$name.csv" "$dest/$kind/$name.csv"
    done
    for name in components ledger mass; do cmp "$a/$name.csv" "$dest/$kind/$name.csv"; done
done
python3 -B test/check_ir_escape.py "$pr" "$shape" "$fit" "$OUT"
for name in surface rings; do cmp "$OUT/$name.csv" "$dest/$name.csv"; done
"${j[@]}" scripts/cloud_ir_faces.jl --distributed --history=fit --start=596 \
    --restart-crossing="$fit/bins-2" "$TABLES" "$Y" "$pin" "$cold" 759 1
h5diff -q "$fit/bins-2/trial-597.h5" "$cold/bins-1/trial-597.h5"
cmp "$cold/bins-1/sequence.csv" "$dest/restart.csv"
python3 -B test/check_ir_intervals.py "$Y" "$longer" "$pr" "$shape" "$fit" "$cold" "$OUT" 1 2 4 8
cmp "$OUT/differences.csv" "$dest/differences.csv"
cut -d, -f1-16 "$OUT/storage.csv" | cmp - <(cut -d, -f1-16 "$dest/storage.csv")
"${j[@]}" test/check_ir_shape_derivative.jl
"${j[@]}" test/test_cloud_ir_match.jl "$Y"
(cd test && python3 -B -m unittest test_ir_profile test_ir_proposal test_refinement_mass test_cloud_ir_chords test_cloud_ir_subdivide test_cloud_ir_gradient test_cloud_ir_audit test_cloud_ir_balance)
```
