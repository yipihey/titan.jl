# What limits the step after the protostar flag?

**Temperature in shell 24** controls Run 102 step 1652. This is a
101-shell continuation of Run 100 from checkpoint 1454. The largest
radiation budget residual and the error that controls the timestep
measure different things. Relaxing the Lyman–Werner error term alone
would leave this proposal unchanged.

[Stage extrema](peaks.csv) · [Checkpoints and histories](replay.tar.xz) ·
[Checksums](inputs.sha256)

The [time refinement and energy audit](refinement/README.md) follows
the same interval at three resolutions and checks heating on both
sides of the molecular transition.

In [four later retries](retries/README.md), the limiting variable
changes from infall velocity to molecular abundance. The replay
separates time accuracy from the cost of repeating gas solves with
the same H₂ field.

## Evidence

The first 208 accepted advances of the branch, steps 1455–1662, span
5,363,123.36 s. The solver logged 205 next steps limited by the controller
and three by Newton retries. The largest local gross radiation residual
relative to radiation energy occurred in group 2 on all 208 steps. The
median of these maxima was 0.201. These ratios do not measure temporal
curvature or establish transport accuracy.

For a direct check, replay step 1652 from the preceding checkpoint.
The proposed 37,718.540345 s step was accepted on its first attempt.
The table gives the maximum weighted error in each selected family,
using the original estimator and relative tolerance 0.0003125.
Face numbering starts at the origin. The step score is the maximum
over all terms. The acceptance limit is 1.2.

| Variable | Location | Score |
|---|---|---:|
| Temperature | shell 24 | 0.496740 |
| He⁺ abundance | shell 22 | 0.074907 |
| Density | shell 26 | 0.051737 |
| Convective speed | face 25 | 0.051120 |
| Radial speed | face 23 | 0.036129 |
| Group 2 energy, 0.7551–11.2 eV | shell 58 | 0.010381 |
| Group 3 energy, 11.2–13.58993546844375 eV | shell 24 | 0.000007495 |

Shell 24 heated from 10,178.772 K through 10,279.026 K at the internal
stage to 10,345.693 K. Using the previous score 0.5431122173 and the
current score, the controller multiplier was 1.1704409933. The next
step used 44,147.325826 s. The largest local radiation budget ratio
on step 1652 was 0.134741 in shell 21, group 2. Diagnosing the cause
of that residual remains a separate problem. One step cannot establish
the limiting variable across the branch.

The production settings reproduced the complete saved Julia state and
all HDF5 datasets. File bytes can differ. The fresh workspace needed six
H₂ transfers compared with five transfers and one cache reuse in the
continuing run. Both needed 15 Newton iterations and 94 GMRES iterations.
Do not treat cold replay timings as production throughput.

An earlier replay with Julia `-O1` failed the exact comparison. HDF5
differences were confined to E, E_lo, F and rho_lo. The maximum absolute
flux difference was 1.62 × 10⁻²⁷ erg cm⁻² s⁻¹. Relative differences
can be large in very faint groups. The failed replay supplies none of
the stage extrema. Keep compiler settings fixed for restart tests.

## Reproduce

Start at the verification checkout root. The independent arithmetic
check needs Python 3.12, h5dump and the archived files. It verifies
checkpoint hashes, stage endpoints, the solver log and the estimator
formula using the reported weights and scales.

```sh
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/controller
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c inputs.sha256)
tar -xJf "$d/replay.tar.xz" -C "$w"
export PYTHONPATH=scripts:test
python3 -B test/check_precision_retry.py "$w/r102" "$d/peaks.csv" accepted
```

For the full replay use Julia 1.12.6 and a clean separate solver checkout
`$B` at `b5830409d6b7bbd651134ec692a7624db3da94f2`. Use the archived
Manifest.toml to instantiate it. Set `$LIT` to the original molecular
table root. The instrumentation checks the estimator source hash and
runs only in this process.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --project="$B" --startup-file=no --compiled-modules=existing -t1 \
  test/precision_retry.jl "$LIT" "$w/r102" "$w/trace" 1652 accepted
h5diff "$w/trace/trial-1652.h5" "$w/r102/ck/ck_000001652.h5"
cmp "$w/trace/peaks.csv" "$d/peaks.csv"
```
