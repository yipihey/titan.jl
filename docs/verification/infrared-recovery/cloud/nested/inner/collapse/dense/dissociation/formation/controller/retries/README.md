# Separating timestep rejections from repeated gas solves

Four rejected proposals in Run 102 used **777 of the 2,099 GMRES
iterations** in steps 1762–1771. The solver advanced 717,038.26 s in
823.22 s of recorded step time. The four steps with retries accounted
for 511.91 s including the accepted work. These are timings of the
original continuation. They include other activity on the machine.

[Attempt scores and work](attempts.csv) · [Stage costs](stages.csv) ·
[Infall and composition](motion.csv) · [Inputs](source.tar.xz) ·
[Replays](traces.tar.xz) · [Checksums](checksums.sha256)

The [precision trial](precision/README.md) repeats the four proposals
with compensated atomic lines and compares states at equal times.

## Timestep decisions

Both stages converged on each rejected attempt. All eight radiation
midpoint tests passed. The separate TR-BDF2 curvature test rejected
four proposals, using a relative tolerance of 0.0003125 and the existing
acceptance limit of 1.2. The table reports the largest normalized
score. Face indices include the origin as face 1.

| Step | Dominant term in both attempts | First dt (s) | Score | Accepted dt (s) | Score | Rejected GMRES |
|---|---|---:|---:|---:|---:|---:|
| 1762 | Radial velocity, face 29 | 119031 | 1.284 | 83322 | 0.525 | 280 |
| 1763 | Radial velocity, face 28 | 99986 | 1.616 | 62926 | 0.258 | 128 |
| 1770 | H₂, shell 26 | 87242 | 1.216 | 61070 | 0.500 | 254 |
| 1771 | H₂, shell 26 | 73283 | 1.336 | 50721 | 0.591 | 115 |

In the first pair the limiting radial velocity moved from face 29
to face 28. The most negative velocity changed location in the opposite
direction, from face 28 at 19.160 R☉ to face 29 at 24.809 R☉ between
accepted states 1762 and 1763. The van Leer velocity slope switches
which of these faces has slope zero. This is a property of the
recorded profiles. It cannot by itself prove that advection caused
the rejections. The reported shock radius is 11.428 R☉.

In shell 26 the fraction of hydrogen nuclei bound in H₂ decreased
from 0.479 to 0.341 over these ten steps as the temperature rose
from 3,233 to 3,419 K. This is an Eulerian abundance change including
advection. A channel analysis would be needed to isolate dissociation.
For the latter two rejected proposals that abundance controls the test.
The largest group 3 (Lyman–Werner) score across all eight attempts was
2.53 × 10⁻⁵. Decreasing its weight would leave these decisions unchanged.

## Why the gas solve repeats

The number of gas solves in an accepted H₂ stage counts each Newton
call, including returns that led to no new transfer. A converged Newton
solve still has to pass the gas energy check. In a cell with a combined
energy equation the solver subtracts the radiation rows from the
temperature row to recover gas power. Its absolute value times the
stage duration must be at most 10⁻⁶ times the cell mass times the
squared sound speed. The stage table gives the largest initial ratio
to this bound over the gas solves, before corrective proposals.
These values describe intermediate iterates.

In the 16 stages of the eight attempts, all 112 gas calls
returned Newton convergence. Only 32 led to a transfer refresh.
The other 80 left the same material field for the next solve. Those
**subsequent calls** used 80 Newton iterations and 586 of 1,294 GMRES
iterations. Of these, 429 GMRES iterations were on proposals later
rejected for time accuracy and 157 on successful attempts. These
counts overlap the cost of rejection. They cannot be added to the 777
above. In particular, the first stage of the initial proposal for
step 1770 spent 25 gas solves, the entire budget, on two refreshes.

In all 80 unsuccessful gas checks, even the best measured correction
still failed at a combined energy row where group 2 (0.7551–11.2 eV)
had the largest absolute radiation residual.

For each unsuccessful gas solve we selected the attempted correction
with the smallest maximum gas defect and inspected the radiation rows
in its worst shell. A large residual in a radiation equation measures
a numerical discrepancy. It does not measure the net physical heating
of that shell. The [atomic line experiment](../refinement/exchange/precision/coupled/README.md)
provides an independent reason to test the optical arithmetic on these
steps while keeping the estimator and all physical terms unchanged.

## Reproduce

Use the [parent environment](../README.md#reproduce), including the
same one-thread settings and the original solver at `b5830409`.
Run from the verification checkout. The source archive stores 11
committed states and the original tables. The trace archive keeps
the measured rows once. It omits the identical endpoint checkpoints.

```sh
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/controller/retries
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c checksums.sha256)
tar -xJf "$d/source.tar.xz" -C "$w"
tar -xJf "$d/traces.tar.xz" -C "$w"
export PYTHONPATH=scripts:test
python3 -B test/check_formation_retries.py --samples-only \
  "$w/extended" "$w/traces" "$w/saved"
for f in motion attempts stages; do cmp "$w/saved/$f.csv" "$d/$f.csv"; done
```

For a fresh replay, set `$B` to the original solver checkout with
the archived manifest and `$LIT` to the molecular table directory.
The observers verify the original method hashes before recording
Newton returns, individual gas energy checks, transfers and controller
maxima. The solver uses its own proposal and retry decisions. Each
step starts from its own previous state with a cold transfer cache.
One transfer can replace a cache hit. The audit compares their sum.

```sh
julia --project="$B" --startup-file=no --compiled-modules=existing -t1 \
  test/formation_retries.jl "$LIT" "$w/extended" "$w/fresh" 1762 1763 1770 1771
python3 -B test/check_formation_retries.py "$w/extended" "$w/fresh" "$w/checked"
for f in motion attempts stages; do cmp "$w/checked/$f.csv" "$d/$f.csv"; done
```

The full check requires the Julia state and all saved HDF5 data to
match. The offline check recomputes the scores from the selected
samples, tests the retry durations and reconciles stage costs with the
original accepted ledgers. These are local replays, separate from the
continuous result.
