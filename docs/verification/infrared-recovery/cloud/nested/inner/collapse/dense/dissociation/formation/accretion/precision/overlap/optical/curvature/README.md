# Does the optical pulse need short timesteps?

**Retain the current optical accuracy setting.** The pulse has measurable
curvature after correcting the [early arrival on the original mesh](../README.md).
In a prescribed transport test at step 2006 the corrected score even
exceeds the controller limit. This is a test of the same optical
coordinate at the same times. It cannot establish whether a fully
coupled solve would retry.

## Two episodes on Run 104

We used 174 consecutive checkpoints at steps 1862–2035, spanning
157.517 days. The optical energy set the maximum curvature in 45 of
173 accepted steps. H₂ abundance set it in 81 and ionized hydrogen
in 27. The remaining 20 came from temperature, velocity, density and
one other abundance. Of the ten rejected time checks, two were optical.
The comparisons below use accepted steps only. The target shells
were 57–60 in the first episode and 57–61 in the second.

| Median score at the recorded shell | Steps 1903–1916 | Steps 2005–2035 |
|---|---:|---:|
| Live solver | 0.750 | 0.717 |
| Replay with the same donor and timestep | 0.729 | 0.717 |
| Same donor, refined time | 0.682 | 0.720 |
| Characteristics from face 47 with energy slopes | 0.868 | 0.874 |

The first reconstruction prescribes the measured optical emission,
absorption, work, motion and angular factors as in the
[earlier pulse test](../travel/README.md). It uses the original time
intervals and the linear incident signal at face 46. Its largest
difference from the recorded three energy coordinates, divided by
their maximum in each interval, was 0.141%. The maximum score
difference was 0.065. Endpoint interpolation does not reproduce
all implicit coefficients.

## Independently checking the boundary signal

Sampling matters for second differences. Linear interpolation at
face 47 gave median scores of 1.082 and 0.862 on characteristics.
Keeping every other sample changed them to 0.192 and 0.888.
To resolve the temporal shape, we used the measured shell 47 energy
density E and its instantaneous donor-equation derivative

    dE/dt = (L46 − L47 + S47) / V47.

Here L is the comoving optical luminosity in erg/s, S is the net
prescribed source in erg/s, and V is volume in cm³. L46 is available
at each endpoint. This is why the test starts one face farther out.
A cubic Hermite interpolant for E multiplied by the face area and
linearly interpolated speed c h gives the incident power. The four
Bernstein coefficients for E were nonnegative in every interval.
Four-point Gaussian integration is exact for this quartic power.

With every other interior snapshot withheld, the [86 omitted
luminosities](omitted.csv) had median absolute errors of 0.006681 L☉
with linear interpolation and 0.000171 L☉ with the energy slopes.
The maximum errors were 0.09985 and 0.00773 L☉. Halving the sampling
frequency changed the median pointwise absolute score difference
between full and sparse input to 0.043 and 0.023 for the two episodes
using slopes, compared with 0.934 and 0.526 with linear input.
This test also subsamples the prescribed exterior coefficients.

For each of the three evaluation times we trace the two faces of
the target cell back to the incident boundary. Both paths are fully
covered. The difference of their cumulative transmitted energies
plus the cumulative local source gives the energy still in the cell.
Initial photons have left both faces. Divide by volume before taking
the same logarithmic curvature as Titan.

## Independent refinements with the same face 47 input

Each row below gives the median absolute difference in score from
characteristics, pairing the same shell and times. The comparison
sums stored energy over subcells before dividing by the parent volume.
Each original speed is held uniform in radius in its parent cell.

| Donor mesh | First episode | Second episode |
|---|---:|---:|
| Original | 0.1467 | 0.1077 |
| 4 pieces per shell | 0.0579 | 0.0347 |
| 16 pieces per shell | 0.0201 | 0.0096 |

Each part of the original interval, before and after the TR time,
has eight TR-BDF2 substeps in this table. Doubling to sixteen on
the finest grid changes scores by at most 0.00445 and 0.00253.
The improved spatial agreement occurs in both episodes.

## What changes at step 2006?

At shell 58 the measured score was 1.130. The characteristic test
gave 1.335 with the same weight and additive offset. With half the
input sampling frequency it gave 1.323. On the finest donor mesh
it gave 1.284. The limit was 1.2. Here the other five groups
contribute most of the radiation energy.

We also replaced the optical share of the offset and the two face
fluxes in the weight. All sampled target temperatures are below
962 K. For such cells Titan uses unit core weight and a radiation
weight between min(1, Δr E_total / (Δt F_abs)) and one, with F_abs
the larger of the two sums of absolute group fluxes. This brackets
the revised score at **1.341–1.505** without evaluating a new gas
state. Of the other 44 samples, three have brackets straddling the
limit and 41 are below. The bracket covers only uncertainty about
the thermal weight. It excludes errors in the input interpolation,
angular closure, other bands and material response. The separate
[absorption experiment](../travel/absorption/README.md) illustrates
one of those sensitivities for the earlier pulse.

## Tables and replay

[Scores](scores.csv) give dimensionless curvature at the recorded
shell k, seconds per step, days since step 1862 and energy density
in erg/cm³. The recorded weight and scale are fixed except in the
two reweighted columns. Donor, half, fine, radial, split4, retarded,
sparse and vacuum use face 46. Half and fine have four and eight
substeps per part. Radial uses constant r²E in a cell. Vacuum uses
speed c and zero sources. The face47 columns use linear input.
Cubic and mesh columns use the derivative reconstruction. Sparse
columns retain both endpoints. [Episode summaries](episodes.csv)
give medians, counts over the limit and absolute discrepancies.
[Other bands](others.csv) give endpoint temperature in K, summed
energy in erg/cm³ and sums of absolute fluxes in erg/cm²/s.

From this verification checkout, using Python 3.12 and xz, run

```sh
export PYTHONPATH=test:scripts
p=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/optical/curvature
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c checksums.sha256)
(cd "$p/../travel" && shasum -a 256 -c checksums.sha256)
xz -T1 -dc "$p/../travel/samples.csv.xz" "$p/more.csv.xz" > "$w/samples.csv"
python3 -B -m unittest test_optical_curvature test_optical_transport test_optical_packets
python3 -B test/test_optical_donor.py --archive "$p/.."
python3 -B test/check_optical_curvature.py "$w/samples.csv" "$p/step_errors.csv" "$p/others.csv" "$w/report"
for file in scores episodes omitted; do cmp "$p/$file.csv" "$w/report/$file.csv"; done
```

The compressed continuation contains only the extra rows, without
a duplicate header. To rebuild from the live lineage use the original
project D, molecular tables LIT, Run 104 and single-thread environment
of the [parent test](../README.md). D is commit
`fd831f992e68da368b9c986de41b22e928c1544f`.

```sh
python3 -B - "$RUN104" "$w/input" <<'PY'
from cloud_slice import _copy_interval
from pathlib import Path
import sys
_copy_interval(Path(sys.argv[1]),1862,2035,Path(sys.argv[2]),1862,None)
PY
cmp "$p/inputs.sha256" "$w/input/pin/prefix.sha256"
(cd "$w/input/pin" && shasum -a 256 *.csv) | cmp - "$p/ledgers.sha256"
julia --project="$D" --compiled-modules=existing --startup-file=no -t1 -O2 \
    test/optical_donor.jl --budget "$LIT" "$w/input" "$w/medium" 1862 2035 46 65
python3 -B - "$w" <<'PY'
from pathlib import Path
import sys
from check_optical_transport import extract, save
w=Path(sys.argv[1])
save(w/"actual.csv",extract(w/"input",w/"medium"))
PY
cmp "$w/actual.csv" "$w/samples.csv"
python3 -B test/check_optical_curvature.py "$w/actual.csv" "$w/input/pin/step_errors.csv" \
    "$w/others.csv" "$w/actual" "$w/input"
cmp "$w/others.csv" "$p/others.csv"
diff -r "$w/report" "$w/actual"
```
