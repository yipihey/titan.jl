# Does the revised infrared solver change the first surface detection?

[Timing brackets](brackets.csv) · [Matched states](phases.csv) ·
[Radial differences](spatial.csv) · [Forces](support.csv) ·
[IR angular balance](balance.csv) · [Conservation](energy.csv) ·
[Cost](cost.csv) · [Explorer](remote98.json)

Runs 97 and 98 first pass Titan's protostellar surface test at step
576, on the same face. At that step Run 98 encloses 0.0011337841 M☉
within 2.4249583 R☉. The mass difference between the two first samples
is 1.74 × 10⁻¹² M☉. There is no resolved change in formation time
at this cadence.

Both calculations began at z = 19 on the same 101-shell Eulerian grid.
[Run 98](../../README.md) reconstructs the previous IR intensity and
uses the revised thermal correction. Both use the RACPPK H₂ spectrum.
The [initial data check](../README.md) and this comparison hold the
physical inputs fixed. This experiment measures the two numerical
changes together. It does not test the absolute accuracy of that spectrum,
the stellar surface definition or the spatial resolution.

## What triggered the flag?

In both runs the speed jump and sonic infall tests already pass
at step 575. The central density is between 10⁻⁴ and 10⁻³ g cm⁻³.
Here the atomic core test also requires a central H₂ fraction below
0.25. In Run 98 the fraction of H nuclei in H₂ drops from 0.262424
to 0.249126, while temperature rises from 6516.1 to 6679.1 K.
The selected boundary is the outer edge of shell 19 and the shock
is at the next face. The independent selection agrees at both
rounding limits of the stored Mach diagnostic.

The first eleven interior faces have speeds below 0.1 of the local
sound speed. At step 576, in units of the absolute gravity moment
there, pressure contributes +1.00735, gravity −1, advection −0.55380,
viscosity −0.00249 and radiation +2.06 × 10⁻⁸. The net is −0.54894.
This is still a dynamically evolving core. All 44 bracketing snapshots
in the force comparison passed the independent gravity test. Face
indices in support.csv count outer edges from 1. In spatial.csv
face 1 is the origin.

## Timing versus structure

Differences are Run 98 minus Run 97. Match in log₁₀(0.75 ρ/M_H)
in cm⁻³ or decreasing central H₂ fraction. The table uses the
bracketing samples and linear interpolation of diagnostics only.

| Marker | Step | Run 97 central T (K) | ΔT (K) | Δtime (s) |
|---|---:|---:|---:|---:|
| 10¹⁹ | 546 | 4111.45 | +0.000223 | −117.13 |
| xH₂ = 0.50 | 554 | 4523.18 | −0.000456 | −117.44 |
| 10²⁰ | 571 | 5935.87 | +0.000592 | −117.29 |
| xH₂ = 0.25 | 576 | 6668.41 | −0.000933 | −117.40 |

At 0.25 the alternative three-point estimates give −117.3983 and
−117.3984 s. This agreement tests interpolation only. The accepted
interval spans 8849 s. Without interpolation the difference between
crossings could be anywhere from −8966 to +8732 s, conditional on
each crossing lying within its bracket.

The saved step 576 samples differ in time by 117.34 s. At the earlier
sample, linearly interpolating continuous fields of the other run
gives a central temperature difference of +2.16 K and an H₂ difference
of −0.000176. Neither surface flag was interpolated. Matching at
xH₂ = 0.25 instead gives a maximum temperature difference of 0.00366 K
and a maximum H₂ difference of 1.98 × 10⁻⁶, both in shell 32.
The largest IR flux difference is at face 34, 0.0226% of the Run 97
peak. This is also the location of the largest IR flux difference
[earlier in the collapse](../README.md). Units and relative norms
in the radial table follow that comparison.

Through step 576 both runs used 3,685 H₂ transfers. Newton counts
were 8,031 and 8,036, and linear iteration counts were 46,731 and
46,614. Each interval contributes once even when a chemical crossing
and surface detection coincide. Both ratios of summed absolute energy
imbalance to gross H₂ escape are 4.86 × 10⁻⁸. In 44 angular samples
per run, independent integration of the IR rays including low words
gave no negative energy and a peak relative scalar discrepancy below
2.35 × 10⁻¹⁰. Global budgets may miss local errors.

The explorer served 581 frames matching the local binary export.
The online comparison checked steps 574–579 against the HDF5 files.
Run 97 yielded CPU time for verification in steps 666 and 671.
All three managed runs yielded briefly for browser checks, affecting
Run 96 step 1149 and Run 98 step 589 as well. Exclude these steps
from throughput comparisons.

## Reproduce

Use Bash, Python 3.11+, HDF5 command line tools and XZ in the
verification checkout. The [additional data](additions.tar.xz)
contain the extended ledgers and 16 new checkpoints. Reuse the
earlier Run 98 checkpoints and Run 97 archive. The state manifest
checks all 45 selected Run 98 checkpoints before analysis.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/infrared-recovery/cloud/infall/onset
s=docs/verification/z19-wide/three-body/hd-cycle/join/intersection/results/start/continuous/spectrum
w=$(mktemp -d)
for dir in "$p" "$p/.." "$s"; do
    (cd "$dir" && shasum -a 256 -c inputs.sha256)
done
tar -xJf "$s/cases.tar.xz" -C "$w" racppk
tar -xJf "$p/../cases.tar.xz" -C "$w" reconstructed/ck
tar -xJf "$p/additions.tar.xz" -C "$w"
(cd "$w" && shasum -a 256 -c -) < "$p/states.sha256"
python3 -B test/check_ir_infall.py --onset "$w/racppk" "$w/reconstructed" "$w/report" 20
for f in brackets phases spatial support balance cost energy; do
    cmp "$p/$f.csv" "$w/report/$f.csv"
done
python3 -B -m unittest test_ir_infall test_cloud_spectrum test_cloud_states
# Optional live verification with the mounted explorer URL and Run 98 directory
# python3 -B scripts/explorer/verify.py "$URL" run98 "$R98" --checkpoints 574 579
```
