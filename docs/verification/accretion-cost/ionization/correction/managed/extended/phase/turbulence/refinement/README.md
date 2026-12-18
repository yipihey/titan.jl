# Convective heat during the stop at face 20

Advancing trial step 1489 in one step carries **18.6% more heat
inward** and integrates **18.0% more species diffusivity** than four
steps. Halving the timestep again from two to four steps still changes
both integrals by about 5% relative to four. The local transport needs
further resolution even when the final velocity is exactly zero.
The [eight-step follow-up](crossing/README.md) tests whether timing
the stop improves the heat and mixing estimates at lower cost.

All three schedules start at the same checkpoint, use the same solver
and advance 44,859.561525291014 s. This is an offline test of the
accelerated trial. The continuous Run 100 trajectory is separate.

| Steps | Last moving stage (s) | First stage at rest (s) | Inward heat (10³⁹ erg) | Integrated diffusivity (10¹⁷ cm²) | Peak error estimate | GMRES iterations |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 26,278 | 44,860 | 1.51919 | 7.21614 | 1.095 | 93 |
| 2 | 22,430 | 35,569 | 1.34618 | 6.41841 | 0.314 | 134 |
| 4 | 22,430 | 28,999 | 1.28089 | 6.11340 | 0.159 | 199 |

[Stage integrals](energy.csv) · [Solver work](work.csv) ·
[Accepted steps](steps.csv) · [IR flux differences](peak.csv) ·
[Fixed-material response](positivity.csv)

## Which samples matter?

Face 20 is the outer face of shell 19, counting the origin as face 1.
The [snapshot comparison](../README.md) inferred 2.041 × 10³⁹ erg
from a straight line between two trial outputs. The actual one-step
integral is smaller. The CSV records outward-positive heat, with
the two terms of each TR-BDF2 step weighted according to the solver.
Using the final luminosity alone would give zero.

The first zero on the four-step grid occurs at the trapezoidal stage
of the third step. The stage begins at 492.24 cm/s. Its mean speed is
246.12 cm/s and it still transports heat. The buoyancy, advection and
diffusion terms there are −0.411, +0.104 and +0.203 cm/s² respectively.
The unconstrained equation would drive the speed negative. The
nonnegative speed constraint is active and its residual vanishes.
The previously estimated stop at 27,294 s falls inside the four-step
bracket. The stage samples cannot locate the exact stop.

The largest endpoint temperature difference falls from 0.1453 K
between one and two steps to 0.0327 K between two and four. The
corresponding velocity differences are 112.7 and 25.0 cm/s. The
maximum H₂ fraction changes are 7.67 × 10⁻⁵ and 1.61 × 10⁻⁵.
Neither endpoint agreement nor turbulent energy bookkeeping ensures
overall conservation. The sum of absolute step imbalances divided by
escaped energy **increases** from 3.64 × 10⁻⁷ to 6.38 × 10⁻⁷ and
2.53 × 10⁻⁶. No accuracy setting changed.

For the first half-step the [fixed-material response](../../../../refinement/README.md)
predicts a negative energy in group 6 of shell 36. Its actual energy
density was positive at 5.13 × 10⁻⁷⁴ erg/cm³. The offline linear
estimate breaks down for this band. No correction was applied.

## Replay

Use Python 3.12, h5dump, h5diff and zstd. ARCHIVE is the
[comparison archive](../../README.md#reproduce). REPLAY is the
local file `turbulence-234/stages.tar.zst`, SHA-256
`07885a5a35ab9b50952540cdd9f1184c5d4af108cbb484f14eb52663bff25bde`. It contains the step records, stage checkpoints and recovered
turbulent terms. Compression reduced the tar from 5,701,632 to
2,746,004 bytes. The replay reuses the comparison archive for the pinned input.

```sh
set -e
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/correction/managed/extended/phase/turbulence/refinement
w=$(mktemp -d)
zstd -dc "$ARCHIVE" | tar -xf - -C "$w" compare/trial
zstd -dc "$REPLAY" | tar -xf - -C "$w"
input="$w/compare/trial"
python3 -B test/test_turbulent_stop.py
python3 -B test/check_continuum_refinement.py "$input" "$w/resolve" "$w/report" 1489
python3 -B test/check_precision_convection.py --event 1488 20 \
  "$input" "$w/resolve" "$w/stages" "$w/validated" 1 2 4
cmp "$w/validated/energy.csv" "$d/energy.csv"
for name in work steps positivity peak; do cmp "$w/report/$name.csv" "$d/$name.csv"; done
```

To repeat the solves, set B to a clean checkout of solver
`b5830409d6b7bbd651134ec692a7624db3da94f2` and LIT to the same
H₂ tables. Use the extracted input above. The observations used
`precision_defect.jl` at `8469170c` and `precision_convection.jl`
at `746b81dd`. Run the two Python checks again with the fresh paths
and output directories. Wall times include compilation and pauses.

```sh
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
julia --project="$B" --startup-file=no --compiled-modules=existing -t1 \
  test/precision_defect.jl --save-tr --exchange --native --single \
  "$LIT" "$input" "$w/fresh" 1489 1 2 4
julia --project="$B" --startup-file=no --compiled-modules=existing -t1 \
  test/precision_convection.jl --event 1488 20 \
  "$LIT" "$input" "$w/fresh" "$w/terms" 1 2 4
```

The one-step checkpoint reproduces the saved trial state. Restarting
halfway reproduces the uninterrupted two-step endpoint under h5diff.
The quarter-step targets are offsets from the original two-part clock.
The final two accepted durations differ from one quarter of the full
step by one floating-point increment in opposite directions. The
checker reconstructs each target and duration without a time tolerance.
