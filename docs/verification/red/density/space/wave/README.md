# Does the velocity peak travel at the sound speed?

The gas at the peak moves slowly outward. The location of that peak
moves rapidly **inward** at about the acoustic speed. Both grids give
this result. The peak amplitude, phase and local pressure gradient are
still sensitive to resolution.

[Runs 50 and 51](../README.md) reach exactly 171343864040.43484 s
(5,429.56 yr), with a zero low clock component in each case. They use
the same tighter time tolerance. The first shell extends from the
origin to 0.03 R☉ in both. Refinement bisects all remaining intervals
in log radius. This experiment does not refine the central sphere.
[Run 49](../../time/README.md) uses the coarser grid at looser tolerance.

| Measured quantity | Run 50 | Run 51 |
|---|---:|---:|
| Shells | 200 | 399 |
| Steps to common time | 33 | 36 |
| First sampled outward maximum (yr) | 3,983 | 3,619 |
| First sampled peak radius (pc) | 0.004800 | 0.005115 |
| Final peak radius (pc) | 0.002237 | 0.001849 |
| Mean peak motion (km/s) | −1.733 | −1.764 |
| Half-interval sensitivity (km/s) | −2.043 to −1.436 | −1.886 to −1.646 |
| Mean local u − cₛ (km/s) | −1.681 | −1.675 |
| Final peak gas speed (m/s) | +17.85 | +27.46 |
| Largest outward shell Mach number at end | 0.01050 | 0.01628 |
| Central temperature (K) | 256.034 | 255.324 |
| Central minus second shell temperature (K) | +1.08e−9 | +6.19e−9 |
| Gas mass inside 0.00906715 pc (M☉) | 0.088269 | 0.088122 |
| Outward moving mass inside that radius (M☉) | 0.008952 | 0.007380 |
| Outward kinetic energy inside (erg) | 1.289e37 | 1.836e37 |
| Velocity at that radius (m/s) | −8.20 | −6.96 |
| Pressure acceleration there (cm/s²) | +1.166e−8 | −4.666e−9 |
| Gravity there (cm/s²) | −1.530e−8 | −1.528e−8 |
| Net acceleration there (cm/s²) | −5.074e−9 | −2.066e−8 |
| Escaped H₂ energy through final step (erg) | 4.36135e44 | 4.37197e44 |
| Signed total energy imbalance (erg) | −5.303e39 | −4.896e39 |
| H₂ transfers including retries | 103 | 112 |
| Newton iterations in the ledger | 286 | 354 |

Track the unique fastest outward face from the first positive sample
to the common time. The pattern speed is the displacement divided by
elapsed time. Shift both endpoints to their midpoints with adjacent
faces to measure sensitivity to position sampling. The interval is
neither a confidence estimate nor a guarantee that the same feature
remains the global peak. The two runs sample slightly different time
windows. The nominal run has only two positive samples, giving −1.30
km/s with a wide range of −1.96 to −0.65 km/s.

For the acoustic comparison reconstruct the local EOS sound speed from
the shell speed magnitude divided by the exported Mach number (Float32).
Average the inward characteristic u − cₛ over the two adjacent shells,
then use trapezoidal integration in time along the sampled peak. This
kinematic check supports an acoustic interpretation without identifying
the excitation mechanism. It would be inappropriate to force the
velocities negative or suppress the wave based on a sign reversal.
The [later central infrared anomaly](../../settling/rays/README.md)
requires a separate radiation test.

The finer grid changes the peak gas speed by 54% and switches the
sign of the pressure force at the original plateau edge. The mass
inside changes by only 0.17% and the total H₂ escape by 0.24%.
The two grids have different adaptive step sequences, and [the time
comparison](../../time/README.md) already shows sensitivity to the
tolerance. No convergence order can be inferred from these two runs.

## Reproduce

Use FIT, TIGHT and FINE as in the [original grid test](../README.md).
The base and fine histories use the fixed plateau radius. In the
selected force, region and power tables the trial columns refer to
the finer grid. Speeds are in cm/s in the pattern files and km/s in
the wave histories. The speed files begin at the second positive
sample, the first point with an elapsed interval.

```sh
set -eu
p=docs/verification/red/density/space/wave
python3 -B scripts/cloud_prefix.py "$FIT" 88 "$p/../../settling/rays/fit"
python3 -B scripts/cloud_prefix.py "$TIGHT" 33 "$p/../../time/fit"
python3 -B scripts/cloud_prefix.py "$FINE" 36 "$p/fit"
python3 -B scripts/red_reversal.py "$TIGHT" 33 --wave | cmp - "$p/base.csv"
python3 -B scripts/red_reversal.py "$FINE" 36 --wave | cmp - "$p/fine.csv"
python3 -B scripts/red_wave_speed.py "$FIT" 27 | cmp - "$p/nominal-speed.csv"
python3 -B scripts/red_wave_speed.py "$TIGHT" 33 | cmp - "$p/base-speed.csv"
python3 -B scripts/red_wave_speed.py "$FINE" 36 | cmp - "$p/fine-speed.csv"
compare_wave() {
  name=$1
  shift
  python3 -B scripts/compare_cloud_forces.py "$@" "$TIGHT" 33 "$FINE" 36 |
    awk -F, 'NR==1 || $4==1 || $4==119 || $4==130 || $4==131' | cmp - "$p/$name.csv"
}
compare_wave force
compare_wave regions --regions
compare_wave powers --powers
```
