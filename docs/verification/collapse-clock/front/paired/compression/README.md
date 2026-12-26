# Compression and shear during collapse

At the [central H₂ threshold](../../../../graded-start/quarter/sonic/README.md)
the connected region above half the maximum compression starts at
the origin and ends at 4.066 R☉ on all three grids. It covers 21,
42 and 84 shells respectively. The strongest compressive shear is
less than 0.4% of peak compression in each case. These [early profiles](early.csv)
show broad, nearly homologous contraction. The precise location of a
maximum on a broad plateau is a poor shock marker.

## Outward motion after the early retreat

[Travel times](passage.csv) between 0.862703 and 1.117048 R☉ use
the outward [peak crossings](events.csv) during steps 661–857.
Run 108 has not reached this interval in this study.

| Profile | Compression time (s) | Compression speed (km/s) | Shear time (s) | Shear speed (km/s) |
|---|---:|---:|---:|---:|
| 101 shells | 33,776 | 5.24 | 34,221 | 5.17 |
| 137 shells | 24,593 | 7.19 | 27,607 | 6.41 |
| 137 evaluated on 101 faces plus origin | 24,417 | 7.25 | 26,680 | 6.63 |

Restricting the finer velocities to the coarse faces changes the
compression passage time by 0.72%. The original 27% difference
between the runs persists. The bracket ranges for the coarse and
fine measurements are disjoint. The finer solution also has a
narrower peak. At 1.117048 R☉, the full shell span above half the
maximum compression is 1.207 R☉ on the coarse grid and 0.584 R☉
on the fine grid. Both span four native shells. The peak rises
from 7.05e−5 to 1.06e−4 s⁻¹. These widths remain sensitive to
resolution and do not establish a converged physical shock thickness.

The [sonic marker](../README.md) touches the shell of maximum compression
at 196 of 197 coarse endpoints and all 197 fine endpoints. Yet its travel
time is 24,590 s and 26,177 s respectively. Proximity at shell resolution
does not imply equal pattern speeds. The largest outward H₂ fraction
jump touches the shell of peak compressive shear at just two fine
endpoints. See [overlap counts](overlap.csv). These tests locate features
of the gas flow independently of chemistry and sound speed. Neither
pattern speed is a verified shock speed.

## Measurement and reproduction

For shell radii a,b and outward face velocities v,w, compression is
3(a²v−b²w)/(b³−a³), the negative spherical divergence averaged over
shell volume. The second diagnostic uses the compressive part of
Titan's tensor viscosity strain, (v−w)/(b−a) + (v/a+w/b)/2.
Set negative values to zero and exclude expanding zones as in the
viscosity activation test. At the origin use v/a = w/b by regularity.
This measures a rate in s⁻¹ and does not include the viscosity coefficient.

Search the whole grid. For each change of the maximum between adjacent
shells interpolate their rate difference to zero and record the common
interface. Direction +1 is outward. Times are seconds since each run's
step 661. Lower and upper bounds reflect output cadence only. Width
counts the contiguous whole shells at or above half peak, with no
subcell fit. Radii and widths use solar units. An overlap counts either
edge of the peak shell. The file profiles.csv is regenerated locally.

Use [paired](../README.md) profiles from steps 661–857 and the three
[earlier profile directories](../../../../graded-start/quarter/sonic/README.md).

```sh
base=docs/verification/collapse-clock/front/paired
python3 -B scripts/graded_compression.py "$base" "$coarse" "$fine" "$out" "$f" "$j" "$q"
python3 -B -m unittest discover -s test -p test_graded_compression.py
```
