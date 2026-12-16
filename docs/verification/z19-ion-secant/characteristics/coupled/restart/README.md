# Run 66 · restart and replay of the early cloud

The [continuation through step 73](continuation/README.md)
checks the cloud against the red ABN02 profiles. It uses this
experiment's original step 40 bundle.
The [step 96 archive](through96/README.md) includes the expanded
explorer replay and diagnostics for rejected steps.
The [step 110 archive](through110/README.md) includes a 34-interval
radiation restart. The [step 120](through120/README.md) and
[step 130](through130/README.md) continuations include checks on
timestep selection, local radiation accuracy and the physical
timescale of central density growth.
The [step 140 archive](through140/README.md) includes the first
consecutive Newton retries and four further central LW flux reversals.
The [step 150 archive](through150/README.md) includes independent
adaptive LW trials. The [step 160 archive](through160/README.md)
includes a shell-level energy audit and replay of the large imbalance
at step 151. The [step 170 archive](through170/README.md)
includes all ten new native checkpoints, chemical timescales
and a comparison of three-body binding power with line cooling.
The [step 180 archive](through180/README.md) continues through
rapid H₂ formation. A [separate response test](through180/response/README.md)
measures how a brighter LW field affects the coupled residual
from the shielded centre to the outer cloud.
The [step 190 archive](through190/README.md) follows the rising
molecular abundance. The [step 200 archive](through200/README.md)
includes a [time refinement study](through200/refinement/README.md).
By [step 210](through210/README.md) the net chemistry in the inner
43 shells destroys H₂ while the whole cloud still produces it.
The [step 220 audit](through220/README.md) checks the HD reaction
cycle, reports the uncertainty in locating peak chemical changes,
and documents the continuation and explorer verification commands.
The [step 230 archive](through230/README.md) includes the reversal
of the central H₂ rate, the loss of the fully thin LW constraint
and a shell-by-shell check of IR energy at both integration stages.
The [IR transition](transition/README.md) stopped the reference run.

## How much work should the Lyman–Werner group receive?

Keep the LW field in both stages of the time integration. The
[fractional effect](through210/lw/lw-step.csv) displayed by the explorer
is Δt |net LW molecule source| / n(H₂). At step 210 it peaks at
4.42 × 10⁻¹⁵. It estimates the importance of the local chemistry
at the endpoint. It cannot bound the error of a frozen field.
Forward and reverse rates can cancel, a pulse can arrive during
the step, and changes to flux can affect other shells.
The [direct sensitivity test](lw-exposure/README.md) separates
the two rates by doubling the LW energy on private copies of
2,000 shell states from steps 211–230. The [step 226 retry](retry226/README.md)
was controlled by the central density error. The [mixed step 235
replay](transition/mixed/through240/README.md#which-term-caused-the-retry-at-235)
found the same cause with an LW score below 10⁻¹⁷ on the rejected
proposal.

The [step 67 example](through130/lw/solver/README.md) shows why
further suppressing the contribution to a global norm is risky.
One thin face exceeded its flux bound by a factor of 355 even
though the global residual passed. The current trials reduce the
work of solving the equations in the following order.

1. Predict the material state on a copy with LW energy and flux
   held fixed. Keep their coupling terms in the material equations.
2. Correct the LW field at that predicted state, including the
   angular response. Scale the radiation equations locally.
3. Solve the coupled system to the original tolerance and recheck
   the radiation equations with the updated material state. Verify
   H₂ line transfer separately. Never accept the predictor alone.

The [native replay](through200/native/README.md) measures the work
and errors at one fixed duration. The [ten-step comparison](through210/native/README.md)
measures performance after warmup. Only [eight local solves out
of 610](through210/native/block-counts.csv) followed an update beyond
the first in a block. The [mixed IR refinement](transition/mixed/README.md#is-the-lw-energy-change-important-to-h₂)
tests how strongly the field changes affect direct H₂ destruction
at later matched clocks. In the [native pulse test](through210/pulse/README.md)
the first coupled solve needed a further radiation correction when
the field brightened. Sustained irradiation tests and a reliable
fallback to the original solver on failure remain necessary before production use.
These experiments leave Run 66 and its controller unchanged.

## Original replay

This is a separate experiment starting at the Run 63 initial state.
It uses [direct ray power](../README.md) in the energy equations on
the same 100 shells. The first 23 clocks are imposed for comparison.
Their step records and all saved profile datasets reproduce the
earlier direct-power trial. Steps 24–40 use the adaptive controller.
The [last state](checked.csv) is at 398,797.06 yr, with central
temperature 158.50 K, density 3.4653 × 10⁻²¹ g cm⁻³ and 0.001155
of hydrogen nuclei bound in H₂. The cloud is still diffuse.

## What is saved

* [Two restart points](checkpoint-18/sha256) at steps 18 and
  [40](checkpoint-40/sha256) include the native material checkpoint,
  a source history, and a [contract](contract.toml) covering the
  solver, method files, runtime, grid capacity, initial run and clock
  schedule. The checksum and HDF5 payload are published together.
  Only the experimental driver understands this wrapper. The native
  hemisphere averages alone cannot continue the transport.
* For each accepted stage retain propagation length, extinction and
  signed emission including the second scattering correction. Recover
  the ordered ray pieces with the same projection and 128-piece limit.
  Compare the reconstructed digest and projected hemisphere means
  before resuming. One interval longer than the longest chord clears
  the old sources. Several short intervals may mix during projection,
  so their summed travel distance alone cannot justify discarding them.
* The [history](restart.csv) peaks at 48 intervals and 169,474 bytes
  at step 24. It drops to two at 25 and one at 27. Step 18 stores
  96,368 ray pieces indirectly in 158,585 bytes. Step 40 uses
  129,783 bytes. This approach still grows with the number of short
  stages since the last complete crossing. A long series of tiny
  steps needs a bounded checkpoint representation before production.
* [Full-precision profiles](cloud.h5) contain the stage integrals,
  energy rows and endpoint profiles. [Packed replay](view/snapshot.json)
  stores 41 frames, including step zero. Compression reduces the binary
  profiles from 2,279,600 to 515,453 bytes without further rounding.
  Only the checkpoint bundles support continuation.

## Checks and cost

A new Julia process loaded step 18. At all [22 subsequent
endpoints](resume/checked.csv) the complete material states, both
clock words, controller, radiation source histories, angular digests
and stage profile datasets matched the uninterrupted calculation
exactly. This includes the loss of old light at 25 and 27. The
[step records](resume/steps.csv) also match. On step 19 the empty
[line cache](resume/restart.csv) costs one extra transfer in place
of one reuse. Neither run encountered a rejected attempt, so this
comparison does not test rollback.

The [40 steps](steps.csv) took 313 accepted Newton and 662 GMRES
iterations with no retries. The largest H₂ closure measure was
2.674 × 10⁻⁹ against 10⁻⁶. Line escape was 1.00093 × 10⁴⁶ erg.
The standard step ledger reconstructs lab power. Substituting the
actual ray boundary energy in that ledger gives a sum of absolute
step imbalances of 1.313 × 10⁻⁹ of line escape. This global ratio
cannot bound the local error of the gas solve.

The maximum adjacent-shell mean infrared depth was 3.06 × 10⁻⁸.
The experiment requires unit streaming weight and stops outside
that regime. The largest absolute shell transport defect divided by
the sum of the magnitudes of the storage, transport and source terms
was 4.83 × 10⁻¹⁶. The ratio of cumulative infrared escape to cumulative
signed emission above the initial bath rose from 0.03415% at step 18
to 76.32% at 23 and 99.924% at 40. Scattering and work enter that
source. H₂ line escape is accounted for separately. This test does
not settle the division of opacity between lines and continuum.

The [first step](cost.csv) took 337 s with 330 s of compilation.
The next 39 took 222 s in total, with median 5.84 s per step.
Peak resident memory was 6.58 GB for the full process including
compilation. Median allocation after the first step was 168 MB.
These costs still warrant work. [Checkpoint writes](writes.csv)
after the first took 0.93 s in total. The bytes in that timing file
are allocations. The sizes on disk are in restart.csv.

The [reader](../../../../../../scripts/cloud_stream_frames.jl) also
recomputed native H₂ populations at all 41 frames. The independent
[profile test](../../../../../../test/check_stream_frames.py) compares
24,000 individual Float32 values exactly against the two stage
datasets and reconstructs 160 history values. The time integrals
allow roundoff for 100 shell terms and two additions per step.
The six new profiles are endpoint angular and scalar excess energy,
their difference formed before export, mean outward ray and lab
luminosity, and mean signed source. The latter three use both stage
durations. The initial profiles have no preceding interval and are
marked missing. Other radiation diagnostics are native snapshots.
Desktop and phone-sized browsers checked histories, selection and both
CSV exports through the existing explorer route.

## Replay with the versioned files

Use solver S at `7dafa1ed` and an empty OUT as in the
[parent instructions](../README.md#reproduction). Run from the
verification checkout. The offline checks need Julia, Python and
HDF5 command-line tools. The browser test uses Node with Playwright.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S")
p=docs/verification/z19-ion-secant
r="$p/characteristics/coupled/restart"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$r/cloud.h5" "$OUT/read"
cmp "$r/steps.csv" "$OUT/read/steps.csv"
python3 -B test/check_stream_frames.py "$OUT/read" "$r/view"
python3 -B bin/titan explore "$r/view"
```

In another terminal with the printed URL and the same r, run
`node test/explorer_ir_stream.cjs "$URL" "$r/checked.csv"`.

## Reproduce the solve

Use the [original Run 63 inputs](../../../README.md)
Y and TABLES. Use the original
[759-step prefix](../../../newton/infrared/cliff/README.md)
at `$OUT/through759/prefix.sha256`. Full and resumed processes must
use the same runtime and inputs. Set the same variables as above.

```bash
pin="$OUT/through759/prefix.sha256"
ref="$p/newton/infrared/faces/matching/through741/proposal/fit/bath"
awk -F, 'NR==1||($1=="constant"&&$2==1){sub(/^[^,]*,[^,]*,/,"");print}' "$ref/sequence.csv" > "$OUT/schedule.csv"
inputs=("$TABLES" "$Y" "$pin" "$OUT/schedule.csv")
driver=(scripts/cloud_ir_coupled.jl --ray-rows --checkpoints=40)
"${j[@]}" scripts/cloud_ir_coupled.jl --test
"${j[@]}" "${driver[@]}" "${inputs[@]}" "$OUT/full" 128
"${j[@]}" "${driver[@]}" --resume="$OUT/full/checkpoint-18" "${inputs[@]}" "$OUT/resume" 128
cmp "$r/steps.csv" "$OUT/full/steps.csv"
tail -n 22 "$OUT/full/steps.csv" | cmp - <(tail -n +2 "$OUT/resume/steps.csv")
"${j[@]}" scripts/cloud_stream_frames.jl "${inputs[@]}" "$OUT/full" "$OUT/pair" 40 "$OUT/resume" 18
cmp "$r/resume/checked.csv" "$OUT/pair/checked.csv"
"${j[@]}" scripts/cloud_stream_frames.jl "${inputs[@]}" "$OUT/full" "$OUT/frames" 40
cmp "$r/checked.csv" "$OUT/frames/checked.csv"
"${j[@]}" scripts/pack_ir_coupled.jl pack "$OUT/full" "$OUT/cloud.h5" ray "$pin" 40
h5diff -q "$r/cloud.h5" "$OUT/cloud.h5"
python3 -B scripts/pack_stream_frames.py "$OUT/full" "$OUT/frames" "$OUT/view"
python3 -B test/check_stream_frames.py "$OUT/full" "$OUT/view"
```

For a continuation alone, substitute `--resume="$r/checkpoint-18"`
in the second driver call. File timestamps, timing, compressed
container sizes and replay provenance including performance can
vary across executions. Compare state datasets and physical records.
