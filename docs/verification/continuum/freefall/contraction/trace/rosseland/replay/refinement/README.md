# Subdividing the corrected step 148

The [Rosseland replay](../README.md) accepted a 94,602,480,070.72 s
proposal. Each calculation here starts at the same step 147 and uses
that replay's final clock, 135,842,304,760,123.19 s. The one-part
replay verifies the entire saved state including the controller.
All runs retain the same physical equations and tolerances.

## Clock resolution

In the [original eight-part attempt](original.csv), a retry
halved the third interval. After the next step the clock was one
representable number below the target. The solver took a 0.015625 s
step, then proposed steps of 0.01875 s and 0.028125 s to start the
next interval. The run was interrupted during this recovery. This
is a floating-point scheduling issue, independent of the
failure that triggered it.

The [new replay](substeps.csv) detects a proposal landing one tick
short and divides the remaining time in two when both steps fit
above the minimum. It only shortens the first proposal. All limits
are applied again for the next solve. The two accepted durations
were 2,956,327,502.21875 and 2,956,327,502.203125 s. The clock
reached 135,783,178,210,078.98 s exactly. The next step was
3,547,593,002.64 s. HDF5 comparisons of the state datasets for
one, two and four parts showed no differences from the original.

## Reproduction

Run in revision 2a8eff2 with the pinned line tables and the intact
a120310 control. Use one Julia and BLAS thread. TRIAL is the corrected
[step 148 file](../trial-148.h5). Use a fresh OUT. For the original
attempt see [the flux audit](../../../flux/README.md).

```sh
julia -O2 --compiled-modules=existing --project=. --startup-file=no -e '
  include("scripts/trace_refine.jl")
  refine_interval(Experiment.H2Inputs.load(ARGS[1]),mkdir(ARGS[2]),
      ARGS[3],148,(1,2,4,8);endpoint=ARGS[4])' "$TABLES" "$OUT" "$ORIGINAL" "$TRIAL"
```

## Accuracy at the matched endpoint

The [eight-part replay](resolution.csv) took 18 accepted TR-BDF2 steps.
From four to eight parts, the maximum fractional difference in density
was 1.54e−4 and in temperature 1.58e−4. Escaped H₂ energy changed by
−1.01e−5 relative to four parts. The gas differences did not decrease
monotonically and retries changed the actual intervals. This study
establishes no convergence order.

The [interior face check](faces.csv) compares |F|/c with the larger
adjacent energy density. Three, zero, six and zero Lyman–Werner faces
respectively exceeded both neighbors for one, two, four and eight
parts. In the four-part state the largest excess was 2.079e−24
erg cm⁻³ at face 55. Peak energy in this group differed by a factor
of 123 between four and eight parts. A small change in total line
energy cannot establish convergence of the weak continuum. Nor does
comparison of staggered values prove a violation at a common point.

Run the following in e39e211 with the [saved endpoints](bins.sha256)
in OUT. Face numbers start at one at the centre.

```sh
python3 scripts/radiation_faces.py "$OUT"/bins-*.h5 > faces.csv
```
