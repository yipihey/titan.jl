# Measuring gas solve retries during accretion after Run 100 step 1454

[Refining trial step 1459](refinement/README.md) tests the largest
local continuum residual and identifies an unresolved IR flux at face 33.
The [extended trial](extended/README.md) measures warm work across
another 16 trial steps and checks differences on the two adaptive clocks.

The two solvers start from the same evolving 101-shell z = 19 cloud.
Run 100 remains the continuous reference. The separate trial includes
the [atomic response](../README.md), the [line transfer optimizations](../../../wings/README.md)
and lossless HDF5 checkpoint compression. The input configuration,
boundary, manifest, one-thread Julia runtime and every initial HDF5
attribute and dataset agree. No gas, chemical or radiation fields
were reinitialized.

**The combined solver accepted 9,006.15353541217 s in one step.**
The control rejected that proposal, then accepted two equal halves.
Trial step 1455 and control step 1456 agree in both clock words.

| Over that same interval | Run 100 | Trial |
| --- | ---: | ---: |
| GMRES iterations including retries | 260 | 55 |
| Newton iterations in accepted attempts | 22 | 10 |
| H₂ transfers | 12 | 5 |
| H₂ escape (erg) | 1.77809747060 × 10⁴⁰ | 1.77809747052 × 10⁴⁰ |
| Absolute H₂ escape minus held energy, summed (erg) | 3.32 × 10²⁸ | 1.48 × 10²⁹ |
| Sum of absolute energy imbalances / H₂ escape | 1.92 × 10⁻⁶ | 3.59 × 10⁻⁷ |
| Gross continuum residual (erg) | 1.49 × 10³⁸ | 5.80 × 10³⁷ |
| Signed continuum residual (erg) | +2.76 × 10³⁷ | +3.41 × 10³⁷ |
| Accumulation within 4.066 R☉ (M☉/yr) | 0.11214229 | 0.11214220 |

The largest temperature difference was 0.001525 K or less (shell 6).
The largest velocity difference was 0.3481 cm/s or less (face 22).
The mass gain over the whole grid agreed with the imposed inflow
within 1.9 × 10⁻¹⁴ relative on both paths. The IR flux difference
peaked at face 33 at 2.3421 × 10⁴ erg cm⁻² s⁻¹, about 3.76 × 10⁻⁵
of the reference peak. The signed continuum residual and the mismatch
between escaped and held line energy both increased. The largest
per-step change in H₂ fraction estimated for a 100% change of LW
illumination at fixed gas state was 4.17 × 10⁻⁶ across the trial,
falling below 2.49 × 10⁻¹³ inside the 10–10,000 K fit range.

## Where the time went

Over 70,832.51 s the trial took six steps, 343 GMRES iterations
and 30 transfers. The ten control steps covering this interval
extended 1,471.05 s beyond it. They took 1,431 GMRES iterations and
54 transfers. Control step 1462 retried its endpoint at the same
duration. This consumed 28 additional Newton and 159 additional GMRES
iterations despite zero recorded timestep rejections. Two rejected
timesteps elsewhere account for the remaining 302 GMRES iterations
outside the retained stages.

At least 82 of the 127 retained gas solves on the control path had
no field refresh. The trial had 24 solves and 24 refreshes. Its
[final process counters](trial-status.toml) record 24 successful
thermal corrections out of 24 proposals. This separation between
repeating the gas solve and recomputing the radiation field is why
counting only line transfers misses much of the cost.
The additional initial profile evaluation brings the process counter
to 31 transfers. The step ledger counts 30 inside the step timers.

The first trial step took 376.9 s including compilation and brief
pauses for verification. The following five advanced 61,826.36 s
in 146.56 s, about 422 physical seconds per wall second. The
process peak was 6.44 GB, including compilation. The last step
allocated 327 MB cumulatively. The input checkpoint shrank from
267,426 to 203,596 bytes without changing its contents. A separate
run on the refinement grid was paused for this trial and analysis.
Exclude Run 101 step 489 from speed comparisons.

These results support a longer test of the combined solver. They
do not establish a steady speedup, convergence at late times or
accuracy through a shock crossing. The largest local ratio of gross
radiation residual to stored radiation energy reached 0.642 on the
trial in shell 16, with group 2 the largest contributor. The ratio
sums absolute stage contributions across all bands before cancellation.
Its effect on the radiation field needs further
time refinement. The trial remains separate from Run 100.

## What the comparison measures

* [Exact budget](budget.csv), [full profiles](profiles.csv) and
  [accretion through fixed radii](rates.csv) stop at the last common
  **accepted** clock, including its low word. Accretion uses the sum
  of both stored density words times the spherical shell volume from
  the origin. The face numbers here are one-based including the origin.
* [Per-step work](steps.csv) includes all recorded steps, including
  attempts discarded before acceptance. Newton counts cover only the
  accepted attempt. `other_newton` is the work outside the retained
  stages of that attempt. GMRES counts include retries at smaller
  timesteps as well. `other_gmres` subtracts the retained stage counts.
* With ordinary H₂ secant the two stages each request an initial field.
  Every gas solve followed by a field refresh adds a request. Subtract
  transfers and cache hits from the retained solves plus two to obtain
  a lower bound on solves repeated at fixed field, clipped at zero.
  Requests from discarded attempts can depress this bound. An endpoint
  initialized from a predicted field would require different accounting.
* [Overlap clocks](overlap.csv) and [shells](shells.csv) sample the
  earlier final time. Linear interpolation applies to observables only.
  The mass span describes variation between the bracketing checkpoints.
  It cannot bound interpolation error inside a step. Shell numbers start
  at one, so shell 21 ends at face 22. [Work](cost.csv) charges the
  entire bracketing step and records the excess physical time.
* [LW sensitivity](lw.csv) uses the same fixed-state diagnostic as
  the [earlier trial](../interval/README.md). It includes an
  extrapolation above 10,000 K. All radiation groups participated
  in both solutions.

## Reproduction

Use Python 3.12 with h5dump and h5diff. From the verification checkout
extract the [saved intervals](measurements.tar.xz) and recompute
the tables. These are analysis slices. Only the initial handoff has a
restart pointer.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/correction/managed
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c inputs.sha256)
tar -xJf "$d/measurements.tar.xz" -C "$w"
python3 -B test/test_managed_trial.py
python3 -B test/check_managed_trial.py report "$w/compare" "$w/report"
for f in "$w/report"/*; do cmp "$f" "$d/${f##*/}"; done
```

To repeat the trial, set B to a clean checkout of
`b5830409d6b7bbd651134ec692a7624db3da94f2` with the saved Manifest.toml,
Julia 1.12.6 and LIT to the verified v1 molecular tables. The parent
used `d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb`. The changes
between recorded source snapshots are [listed here](changes.txt).

```bash
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
mkdir -p "$w/seed/ck"
cp "$w/compare/handoff.toml" "$w/seed/latest.toml"
cp "$w/compare/parent/"{config.toml,boundary.toml,provenance.json} "$w/seed/"
cp "$w/compare/parent/ck/ck_000001454.h5" "$w/seed/ck/"
"$B/bin/titan" branch "$w/seed" --out "$w/repeat" --h2-tables "$LIT" \
    --existing-cache --steps 6 --wall 1200 --every 1 --snap 1 --until 3.15576e14
for f in "$w/compare/trial/ck/"*.h5; do h5diff -q "$f" "$w/repeat/ck/${f##*/}"; done
```

With access to the original managed run and its branch, the command
`python3 -B test/check_managed_trial.py capture "$RUN100" "$TRIAL" 1464 1460 "$w/new"`
verifies the parent, handoff and histories. The archive omits the
redundant explorer exports. Its comparison uses the recorded ledgers
and checkpoints. The separate status file is a copy from the end of
the six-step process.
