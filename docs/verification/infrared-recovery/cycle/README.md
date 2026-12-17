# Infrared flux oscillations in the accreting cloud

The [time-dependent comparison](boundary/README.md) uses all 44
accepted stages to separate the emerging radiation at face 32 from
transport farther out. Reconstruction reduces the discrepancy at the
first common time for both tested initial profiles.

[Inputs and stage data](cases.tar.xz) · [Retry counts](cycle.csv) ·
[Detrended swings](amplitudes.csv) · [Stationary test](stationary.csv) ·
[Time estimates](estimates.csv) · [Angular contributions](curvature.csv) ·
[Shell histories](fields.csv) · [Equal-time differences](matched.csv) ·
[Work and energy](work.csv)

## What repeats?

From Run 96 step 711 through 1053, a time-error rejection recurs every
six steps. In the 57 complete cycles starting at 711 through 1047,
the flux at face 32 alternates on every step. Face 1 is the origin,
so face 32 lies between shells 31 and 32. The flux itself stays positive.
For each cycle remove the straight line connecting adjacent equal
phases as a function of physical time and divide the remaining range
by the absolute initial value.

| Quantity | Minimum swing | Maximum swing | Cycles with five reversals in six increments |
|---|---:|---:|---:|
| IR flux at face 32 | 0.01426 | 0.01449 | 57 |
| IR energy in shell 32 | 0.001130 | 0.001200 | 57 |
| Temperature in shell 32 | 5.14 × 10⁻¹⁰ | 6.08 × 10⁻¹⁰ | 0 |
| Density in shell 32 | 1.28 × 10⁻¹⁰ | 1.31 × 10⁻¹⁰ | 0 |

Reversals count changes in sign of successive raw increments. Pressure,
gravity, chemistry and radiation are all active in the original calculation.
The material at this location evolves smoothly while radiation oscillates.
A [previous controller experiment](../../lw-predictor/control/collapse/history/hot/cycle/README.md)
shifted the retry by one step.

## Does reducing the timestep cure the flux error?

Freeze the density, emissivity, extinction, work, scattering source,
CMB and geometry at 1042. Independently integrate the stationary
intensity along the angular mesh. Use the exact same segment means for
both history representations. In this test the material and matching
to the moment solution are held out. The stationary transfer solution
must remain stationary. The mesh, incoming field, sources and duration
are common. Subdivide each of the six recorded durations or each of
six equal intervals covering the same time.

| Substeps per interval | Original durations, constant history | Equal durations, constant history |
|---:|---:|---:|
| 1 | 4.27% | 4.52% |
| 4 | 6.90% | 6.99% |
| 16 | 7.69% | 7.72% |

The entries are maximum absolute errors in the final flux divided by
the peak absolute stationary flux over faces with positive angular
weight. The largest discrepancy occurs at face 32. Its weight is
0.61772. The reconstructed sweep keeps this measure below 6 × 10⁻¹⁶
at **all** sampled times and subdivisions. The steady balance defect
is 2.04 × 10⁻¹⁶ or less. The constant representation loses the
variation of intensity along a chord every time the history is stored.
More time steps alone cannot recover that information. The reconstructed
profile assumes stationary emission subject to a nonnegative incoming
intensity. The null test favors that assumption by construction. See
the [independent transient path test](../README.md) for its limitations.

## Coupled comparison

The experimental solutions begin with the unmodified Run 96 state
and proposal at 1042. Use both clock words at 1048 and 1054 as
targets. The first interval lasts 291.978577 s and the second
291.989946 s. To land on both clock words, the comparison can halve
the remaining duration repeatedly. It also balances the last two
steps if two equal halves reach the target exactly and avoid a short
final step. The recorded proposals and caps distinguish these cases
from time-error rejections. A fresh
line cache is used at each replay start. The reconstructed trial
continues from its own endpoint at the first target. All trials use
six radiation groups, full molecular transfer and the original
physical configuration and error tolerances. None is a continuation
of the flagship run.

| Interval | History | Accepted | Time retries | GMRES iterations | H₂ transfers | Sum of absolute energy imbalances / H₂ escape |
|---|---|---:|---:|---:|---:|---:|
| 1 | Run 96 | 6 | 1 | 199 | 36 | 0.000438 |
| 1 | Constant replay | 6 | 0 | 164 | 31 | 0.000375 |
| 1 | Reconstructed replay | 9 | 1 | 257 | 52 | 0.000519 |
| 2 | Run 96 | 6 | 1 | 190 | 36 | 0.000366 |
| 2 | Reconstructed continuation | 7 | 0 | 183 | 36 | 0.000196 |

All 23 replay attempts were limited by group 1 infrared energy.
Dropping LW from the error maximum at the same stages leaves every
estimate unchanged. The largest LW term was 9.75 × 10⁻¹¹ or less
against a rejection threshold of 1.2. See the [heating sensitivity
test](../../lw-predictor/control/accretion/README.md) for the risk of
relaxing LW accuracy based on molecular loss alone.

Run 96 used `6607545c565d626c57a2536a90d3b4e5048c1388`. Both replays
use `c65077b53d199de2a43b4af495bbd7a31755e6ea`. The strict control
with reconstruction off failed the full state equality check at
1043 across revisions. At that same first clock, the constant replay
differs from Run 96 by up to 1.46 × 10⁻¹¹ K and 9.16 × 10⁻¹⁶ in
absolute H₂ fraction. Use the two replays on the same revision to
isolate reconstruction with an adaptive schedule. Even the constant
replay has a different schedule from Run 96 once capped.

| Trial relative to reference | Maximum ΔT (K) | Maximum absolute ΔxH₂ | Maximum IR flux difference / reference peak |
|---|---:|---:|---:|
| Reconstructed vs constant, first target | 1.0284 × 10⁻⁴ | 5.48 × 10⁻⁸ | 3.0265% |
| Reconstructed vs Run 96, first target | 1.0334 × 10⁻⁴ | 5.51 × 10⁻⁸ | 3.0808% |
| Reconstructed vs Run 96, second target | 2.1951 × 10⁻⁴ | 1.19 × 10⁻⁷ | 2.9293% |

Switching histories immediately raised the error on the 46.76 s
attempt from 0.363 to 4.395. After the first target, the next four
unrestricted reconstructed steps lasted 30.42, 45.63, 68.45 and
81.88 s. The last three steps were capped to 32.81, 16.40 and
16.40 s. The 96.77 s proposal was never tried. The first interval
cost more transfers with reconstruction and the second tied Run 96.
There is no demonstrated speed gain here.

In curvature.csv, leading marks the shell setting the accepted
time error. The signed unweighted curvature is split into inward
and outward rays. In the reconstruction the leading shell moves
from 31 to 38 over 583.97 s. Radial light travel from face 32 to
the edges of shell 38 takes 464–638 s in vacuum. This comparison
does not establish the propagation speed or physical origin of
the disturbance. The [independent Run 98](../cloud/README.md) avoids
the abrupt switch of representation at step 1042.

The first solve in each process includes compilation. Peak process
memory was 3.16–3.29 GB. See cost.csv in each replay for cumulative
bytes allocated per step and peak resident memory. Exclude live Run
96 steps 1057 and 1059 and Run 97 steps 611, 614, 618, 619, 626 and 630
from timing comparisons because analysis temporarily used their CPU
slots. Work counts in this report are independent of these pauses.

## Reproduce the comparison

Run from the verification checkout with Bash, Python 3.11 or later,
HDF5 command line tools and XZ. The archive contains the checkpoint
subset, ledger slices, selected values and digests for steps 700–1053,
the fixed medium and the coupled replay checkpoints and stage data.
The checker verifies the overlapping history against full checkpoints
from 1042 through 1053. Earlier history is a recorded extract.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/infrared-recovery/cycle
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/cases.tar.xz" -C "$w"
(cd "$w/input" && shasum -a 256 -c ck.sha256)
python3 -B test/check_ir_cycle.py "$w" "$w/report"
for f in cycle amplitudes stationary estimates curvature fields matched work; do
    cmp "$p/$f.csv" "$w/report/$f.csv"
done
python3 -B -m unittest test_ir_cycle test_ir_proposal test_ir_profile test_lw_control
```

For fresh solves set J to the instantiated and precompiled Julia 1.12.6
project at `c65077b5` and LIT to the matching popiii_lit data directory.
The script instruments the digest-checked time estimator in a separate
process. An optional `control` mode enforces exact equality at every
original clock and is expected to stop at 1043 on this revision.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
j=(julia --startup-file=no -t1 --compiled-modules=existing --project="$J")
u=$(mktemp -d)
cp -R "$w"/{input,window,second} "$u/"
"${j[@]}" -O1 test/ir_cycle_steady.jl "$LIT" "$u/input" "$u/fixed" 1042 1048
for mode in constant shape; do
    "${j[@]}" test/ir_cycle.jl "$LIT" "$u/input" "$u/$mode" "$mode" 1042 1048
done
"${j[@]}" test/ir_cycle.jl "$LIT" "$u/input" "$u/continued" shape 1048 1054 "$u/shape/trial-1051.h5"
python3 -B test/check_ir_cycle.py "$u" "$u/report"
diff -r "$w/report" "$u/report"
```
