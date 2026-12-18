# Two Run 99 retries with a second continuum correction

The [continuous comparison](interval/README.md) tests the correction
over 20 managed steps with two output schedules.

The [first retry](../README.md) followed convergence of the inner Newton
solves. A held-field gas energy check at shell 17 was still open.
In solver `1be8caa9`, when an existing local radiation correction leaves
the gas check open, the solver uses the recomputed coupled residual
to propose one more diagonal correction. This captures the first
response of the transport and material terms to the original update.
Further failures return to the coupled solve. Neither the CMB boundary
nor the error tolerances change.

Relative changes bounded by a and b in succession are bounded by
a + (1 + a)b relative to the initial state. If the initial Newton
correction used d, the second update has at most (tol − d − a)/(1 + a)
left. Both passes keep the same IR eligibility and thermal row selection.
The solver still checks the full gas equation, convection, residual
merit and improvement of the radiation residual before accepting the
state. Passing the local gas check alone does not imply acceptance.

## Cost over identical physical intervals

Start with the proposal stored at each original checkpoint. Use the
same final time, including its low word, for the original managed
trajectory and each independent replay. The second interval was selected
after the solver change without retuning it. These are two deliberately
difficult intervals, not a sample of average run performance.

| Start | Interval (s) | Managed GMRES | Replay GMRES | Managed wall (s) | Replay wall (s) | Replay error estimate |
|---:|---:|---:|---:|---:|---:|---:|
| 1196 | 8275.913 | 468 | 62 | 165.54 | 114.16 | 0.172 |
| 1240 | 7594.185 | 240 | 62 | 123.18 | 33.41 | 0.579 |

Each managed interval had one retry and two accepted steps. Both
replays took one full step with six H₂ transfers. The first replay
includes 76.69 s of compilation. The second ran in the same process.
Peak process RSS was 3.27 GB on one Julia thread. The observer and
the different cache histories limit timing comparisons. The worst
gas residual divided by its limit after the second pass was 0.847
and 0.671 respectively on the full steps. Some second corrections
on the subdivided steps still failed and were discarded.

## Accuracy checks

Repeating the **two half steps** used by the managed solver on both
intervals gives maximum endpoint differences below 1.2 × 10⁻¹⁰ K
in temperature and 7.4 × 10⁻¹⁵ in the H₂ fraction. Restoring the
intermediate checkpoint with a fresh workspace reproduces the full
two-step endpoint exactly for both replays, including the HDF5 data.
This tests a restart of the candidate solver. Run 99 itself continues
on the original solver. A second process without the observer reproduced
every stored HDF5 dataset, accepted sequence, flux and profile comparison.

| Maximum absolute change | 1196, 1 vs 2 | 1196, 2 vs 4 | 1240, 1 vs 2 |
|---|---:|---:|---:|
| Temperature (K) | 0.11047 | 0.02552 | 0.04039 |
| Density (g cm⁻³) | 3.93 × 10⁻⁷ | 9.06 × 10⁻⁸ | 8.54 × 10⁻⁹ |
| Velocity (cm s⁻¹) | 10.70 | 2.74 | 6.50 |
| H₂ fraction | 9.41 × 10⁻⁶ | 2.36 × 10⁻⁶ | 1.17 × 10⁻⁶ |
| Endpoint IR flux (erg cm⁻² s⁻¹) | 23,563 | 42,597 | 26,091 |
| Mean IR flux (erg cm⁻² s⁻¹) | 23,755 | 42,859 | 26,248 |

The IR columns compare the comoving flux at fixed faces. For TR-BDF2
with γ = 2 − √2, weight the endpoint by (1 − γ)/(2 − γ) and split
the remaining weight equally between the start and intermediate stage,
then average over actual substep durations. These values exclude advection
and pressure work. The largest differences occur just outside shell 32
at 4.8514 × 10¹² cm (row 33 includes the origin in the face count).
For the first interval the mean flux discrepancy grows from 3.77 × 10⁻⁵
to 6.80 × 10⁻⁵ of the finer profile peak. Time integration does not
remove the discrepancy.

At this face the [initial energies](original/peak.csv) immediately
inside and outside are 1.30 × 10⁶ and 8.74 × 10⁵ times the IR bath
energy density. The [later interval](later/peak.csv) begins within
1% of those ratios. Even the smallest flux difference listed above
is over eleven times c times the bath energy density. This scale
comparison argues against direct CMB flux as the cause. It cannot
exclude amplification of errors elsewhere in the coupled solve.

Signed energy imbalance in the first interval is 4.70 × 10³⁴,
1.35 × 10³⁵ and 6.77 × 10³⁴ erg for one, two and four substeps.
The absolute continuum residual sum reaches 4.46 × 10³⁷ erg on
the finest subdivision. The nonmonotone flux and energy discrepancies
need further investigation before using this solver for a continuous
trajectory. These experiments do not demonstrate physical convergence.

[First work](original/work.csv) · [Corrections](original/corrections.csv) ·
[Profiles](original/profiles.csv) · [Flux](original/flux.csv) ·
[Second work](later/work.csv) · [Corrections](later/corrections.csv) ·
[Profiles](later/profiles.csv) · [Flux](later/flux.csv) · [Replay data](replay.tar.xz)

The solver passed all 59 local closure checks, the smoke and managed
workflow tests, a two-step Eulerian run, 12,726 solver tests and
518 production checks. The solver checkout contains the source and
test commands. The verification checkout contains the replay driver
and reductions.

## Reproduction

Use the [verification environment](../README.md#reproduction) and a
fresh directory. The replay archive includes the original steps 1240–1242
and the isolated solver experiments. No intermediate Run 99 history
from steps 1228–1239 is required to replay either proposal.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/transfer/precision/ledger
b="$d/retry/span"
a="$d/storage/run99"
r="$a/later"
e="$a/boundary/through1227"
p="$a/boundary/correction"
w=$(mktemp -d)
for dir in "$b" "$b/branch" "$a" "$r" "$e" "$p"; do
    (cd "$dir" && shasum -a 256 -c inputs.sha256)
done
tar -xJf "$b/branch/branch.tar.xz" -C "$w" branch
mv "$w/branch" "$w/live"
tar -xJf "$a/extension.tar.xz" -C "$w"
tar -xJf "$r/through1185.tar.xz" -C "$w"
tar -xJf "$e/extension.tar.xz" -C "$w"
tar -xJf "$p/replay.tar.xz" -C "$w"
python3 -B test/check_precision_defect.py "$w/live" "$w/later" "$w/native" "$w/results"
for k in original later; do
    for f in "$w/results/$k/"*.csv; do cmp "$f" "$p/$k/${f##*/}"; done
done
```

For the solver replay set N to the Julia 1.12.6 checkout at
`1be8caa9a34a11dd44d23fdb15086545999ac99d` and LIT to the verified
v1 tables. Run these in the same shell. The observer checks the
solver file hash and records the residuals on the second pass. Omit
`--observe` for an independent rerun without the observer.
Wall, compilation and memory measurements are process dependent.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
julia --project="$N" --startup-file=no --compiled-modules=existing -t1 \
  test/precision_defect.jl --observe "$LIT" "$w/live" "$w/later" "$w/fresh"
python3 -B test/check_precision_defect.py "$w/live" "$w/later" "$w/fresh" "$w/comparison"
for f in "$w/native/"*/*/*.h5; do h5diff -q "$f" "$w/fresh/${f#"$w/native/"}"; done
for f in "$w/native/"*/*/sequence.csv; do cmp "$f" "$w/fresh/${f#"$w/native/"}"; done
for f in "$w/results/"*/{profiles,flux,peak}.csv; do cmp "$f" "$w/comparison/${f#"$w/results/"}"; done
```
