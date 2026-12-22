# Molecular core in the graded z = 19 cloud

[Run 106](../graded-start/README.md) used source 471c4992, 101 fixed
spherical shells, coupled H₂ line transfer and binary continuum opacity.
This [history](history.csv) checks all 100 accepted endpoints from step
300 through 399. The central reference hydrogen density Xρ/m_H rose
from 2.19e10 to 3.79e13 cm⁻³ with X = 0.75.

## Central collapse

The left face stayed at rest at radius zero. The central temperature
rose from 847.70 to 1640.00 K. Its excess over the second cell never
exceeded 2.42e-8 K. The maximum central density ratio to the second
cell was 1 + 3.35e-10 or less. This excludes a large isolated central
temperature excursion in the captured states. A flat unresolved core
or a systematic error affecting multiple cells could pass this check.

The molecular fraction of hydrogen nuclei rose from 0.26835 to 0.98994
at step 385 and then declined to 0.98062. Determine the cause of this
turnover from the individual rate and transport terms before attributing
it to dissociation.

The local free-fall reference time is √(3π/(32Gρ)) at the endpoint,
using central gas density only. The logarithmic central density increase
per reference time ranges from 1.114 to 1.741. This is a local rate,
not a prediction of time remaining to a singularity. At 399 the accepted
step was 1.11e7 s and the reference time was 2.28e8 s. Pauses for
diagnostics affect wall timing only. No wall times enter these metrics.

## Line energy

The largest positive shell share ranged from 11.13% to 14.56% and
occurred in shells 54–58. Shares use only positive shell powers. The
signed sum uses every shell and differs from the outer line luminosity
by at most 5.12e-8 relative to the larger magnitude. The integrated
continuum return reached 4.42e-6 or less of net gas loss.

In the archived run source, ResidualAssembly.jl disables analytic H₂
emission when line stages are present. ZoneResponse.jl retains HD in
the molecular IR term. H2Material.jl subtracts continuum absorption
once from the line rate, and the energy residual adds this net loss
times volume. The saved h2_line_net already includes that subtraction.
The returned column is a separate diagnostic and must not be subtracted
again. Power columns are in erg/s. This endpoint check does not measure
stage-lag errors, resolve individual line shapes or establish accuracy
when continuum absorption dominates.

## Reproduction

Use a managed copy of the run with checkpoints and exported frames
through step 399. The script checks the frame geometry, gas fields and
velocity against the checkpoint after Float32 rounding. It integrates
using full-precision checkpoint radii and verifies each timestep with
the compensated clock. Stored radiation profiles still have Float32
precision. Supply a new output file.

```sh
python3 test/test_molecular_core.py
python3 scripts/audit_molecular_core.py "$RUN106" 300 399 "$OUT/history.csv"
bin/titan test h2
```
