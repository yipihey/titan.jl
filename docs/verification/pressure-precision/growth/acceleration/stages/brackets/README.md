# Thermal evolution under timestep refinement

[Crossing times](phase.csv) · [24 profiles and force moments](profiles.csv) · [Saved checkpoints and binary frames](brackets.tar.xz)

Runs 93 and 94 use the [same 101-zone experiment](../../README.md)
with temporal error targets 0.005 and 0.00125. At each first crossing
the table records both adjacent accepted states. These pairs describe
sampling in time. They give neither interpolated values at a common
density nor uncertainty bounds on a nonmonotone observable.

At 10⁸ hydrogen nuclei cm⁻³ the central temperatures are 333 and
358 K in Run 93 versus 386 and 404 K in Run 94. The difference extends
over a finite mass. Inside face 64 (1.891 × 10¹⁶ cm), the mass-weighted
temperatures are 430 and 462 K versus 473 and 494 K. The central H₂
fractions per H nucleus are 0.00450–0.00490 versus 0.00401–0.00426,
counting both nuclei. HD fractions per D nucleus are 0.00473–0.00519
versus 0.00429–0.00459. These correlated changes warrant a further
time refinement before assigning a cause.

Run 95 repeats the [Run 93 command](../../../../exchange/surface/heat/closure/integrated/README.md)
with `--rtol 0.0003125` and a fresh output directory named
`quarter`. The initial state and metadata match by h5diff. The
provenance agrees after excluding these two arguments. The paired
comparison here uses only Runs 93 and 94. For the next pair, use
Runs 94 and 95 as control and trial in the final command below.

By 10¹¹ cm⁻³ the temperature pairs overlap at the centre and in the
shared sphere. Run 94 reaches this density between 1,872 and 1,909
Julian years later, allowing for both time brackets. This offset matters
when comparing short late phases at fixed age.

For each quartet the common outer face is the smallest of the four
last faces before density first falls below half its central value.
The pressure and gravity moments use the same dual gas weights and
radii. Gravity is normalized to −1. Pressure supplies 0.831–0.843
at 10¹¹ cm⁻³. Advection is also inward. The integrated force at one
instant does not measure the error in the acceleration over a step.
All 24 gravity profiles match the reconstruction including the static
halo. The peak relative cumulative gas mass discrepancy is below
3.5 × 10⁻¹⁵. These checks do not establish temporal convergence.

## Reproduce

The mobile explorer test reads this table and the live run catalog.
With Playwright and Chromium available, run
`node test/explorer_hydrogen_crossings.cjs "$VIEWER" "$d/profiles.csv" run93 run94`.
At 375 pixels all 24 steps, temperatures and rounded H₂ and HD
fractions matched, with a maximum relative error of 2.0 × 10⁻¹⁵ in
the reconstructed hydrogen density. The older mass density test
`node test/explorer_crossings.cjs "$VIEWER" run74 run75` also passed.

Use Python 3.11+ and HDF5 utilities from the verification checkout.
Set work to an empty directory. The optional final command checks
every original checkpoint and milestone before selecting the profiles.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/pressure-precision/growth/acceleration/stages/brackets
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/brackets.tar.xz" -C "$work"
cmp "$work/brackets/phase.csv" "$d/phase.csv"
python3 -B test/test_cloud_slice.py
python3 -B test/check_collapse_brackets.py "$work/brackets" | cmp - "$d/profiles.csv"
python3 -B test/check_collapse_brackets.py --save "$RUN93" "$RUN94" 11 "$work/rebuilt" | cmp - "$d/profiles.csv"
```
