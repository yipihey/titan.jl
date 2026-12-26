# How rapidly does the common shell drain?

The [fixed shell](../README.md) extends from 0.862703 to 1.117048 R☉.
Use the zero crossing of its instantaneous fractional mass rate to
align the three runs. Each [window](snapshots.csv) contains one
positive to negative crossing. Interpolate that rate linearly in
elapsed seconds, then interpolate each [quantity](aligned.csv)
independently between the two checkpoints enclosing each requested
time. The mass interpolated at the crossing sets the reference for
the fraction lost. This only estimates the peak mass. Substep
curvature and the timing of the reversal are unresolved.

| Run | Cells in shell | Mass lost after 14,000 s | Fractional mass rate (s⁻¹) |
|---|---:|---:|---:|
| 106 | 1 | 2.08% | −3.151e−6 |
| 107 | 2 | 4.91% | −7.561e−6 |
| 108 | 4 | 7.66% | −1.247e−5 |

The fine grid drains 65% faster than the intermediate grid at this
time in fractional terms. For rate1 and rate2, volume average density
onto one or two cells per parent, retain the original shared face
velocities, then repeat the graded van Leer flux reconstruction before
time interpolation. At intermediate spacing Run 108 gives −1.319e−5
s⁻¹, a 74% excess over Run 107. The evolved states contribute to the
difference even with common reconstruction and a shared event clock.
These samples cannot establish spatial convergence.

The CSV inner and outer columns use **outward** positive flux in g/s,
mass is in g, T is central temperature in K and elapsed is measured in
seconds from the first checkpoint of each window. The explorer plots
**inward** positive flow for ease of reading during collapse. Its
per-zone rates refer to individual native cells.

From the repository root with three run directories and a new destination,
run `python3 -B scripts/graded_drain.py "$F" "$J" "$Q" "$new_output"`
in Run 106, 107, 108 order. Check the saved interpolation and uniform
contraction with `python3 -B test/test_graded_drain.py`.

## Phone replay

Append `?run=run108&view=draining&step=624&zone=63` to the explorer
root. The density change panel separates compression from the remaining
transport term. The latter includes numerical reconstruction effects.
The face inflows use reconstructed speeds and Float32 archive fields.
Use checkpoints to quantify differences near cancellation.

With Playwright and Chromium installed, run
`node test/explorer_drain.cjs "$base_url" docs/verification/collapse-clock/front/paired/retreat/history.csv`
against the archive with a trailing slash on the base URL. The 375 px
browser replay checked both CSV exports and all 17 density-limited
Run 108 samples. Maximum relative errors were 4.58e−7 for face flows,
1.38e−5 for net density rate, 1.74e−6 for compression and 1.40e−6
for advection, rounded up. These are sample errors, not uniform bounds.
