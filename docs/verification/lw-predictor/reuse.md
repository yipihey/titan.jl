# Reusing identical infrared transport inputs

The [workspace continuation](workspace/README.md) tests the same
idea without the native LW predictor at greater optical depth. It
also verifies restart across a rejected step.

The mixed radiation solver repeatedly needs the same infrared
response while forming derivatives, including those used for the
Lyman–Werner prediction. Reuse those results first. This experiment
keeps the original LW predictor, including its full relative
correction test. It is separate from the [dose experiment](README.md).

## Why the reuse is exact in this experiment

In the fixed-grid Run 66 driver a frozen angular derivative uses
ordinary floating-point values for the IR ray sweep while evaluating
the local derivatives separately. Changing the derivative direction
can leave every ray input unchanged. The [one-entry cache](../../../scripts/reuse_frozen_ir.jl)
intercepts just this method. It requires the same process-local
stream, the same incoming angular field by identity and the same
prepared source, bath, duration, stage coefficient, shell energies,
extinctions, source vector and scattering coefficients. Array
comparisons use `isequal`, including the sign of zero. There is no
tolerance on agreement.

The source enters the radiation calculation as an input and is
overwritten by the scatter iteration. Preserve both its incoming and
outgoing values. The cache copies the shell averages, endpoint
energies, powers, pressure moments and final scattering iterate.
Consumers receive private arrays. At 100 shells the ten copied
vectors occupy 8,008 bytes of floating-point storage, excluding
headers and references to the existing stream and input. The full
angular history is never copied into the cache.

Calls with a diagnostic sink, dual numbers or a non-frozen view
still compute the rays. Each acceptance installs a new angular
field and clears the prepared source. The driver finishes projecting
and reducing the history before another call. This ownership
contract is essential. Identity would be insufficient if a caller
could edit the source in place between evaluations. The cache
expires at each step and is absent from checkpoints. The experiment
requires one thread and the pinned driver source. In a general
solver this state belongs to the radiation workspace for one
integration.

The [unit tests](../../../test/test_reuse_frozen_ir.jl) check
invalidation, mutation after return, signed zero, one-ulp changes,
the angular field identity and bypass for other argument types.
In the initial test one input buffer was accidentally passed back
after the solver had changed it. The cache correctly missed. Giving
both evaluations the original source fixed the fixture.

## Measured work

Start both processes from the original checkpoint 230. The control
first reproduced the [archived predictor](../z19-ion-secant/characteristics/coupled/restart/transition/mixed/lw-trial/README.md).
Changing only the reuse policy then removed 1,179 of 3,293 IR
transport calls and 4,117 of 11,505 angular sweeps across four
accepted steps. The [control comparison](reuse/control.csv) and
[reuse comparison](reuse/reuse.csv) include all measurements.

| Steps 232–234 | Control | Exact reuse |
|---|---:|---:|
| Elapsed (s) | 237.93 | 208.49 |
| IR transport calls | 2,540 | 1,648 |
| Angular sweeps | 8,879 | 5,765 |
| Inner scattering iterations | 12,720 | 8,268 |
| Cumulative allocations (GB) | 11.12 | 10.93 |
| Peak process RSS including startup (GB) | 6.96 | 7.00 |

Those three steps advance 5,522,281.48 s and include no timed
compilation. They took **12.4% less time** in this single comparison.
The machine was shared and concurrent workloads varied. Treat the
35.1% reduction in angular sweeps as the more transferable result.
Compilation dominates step 231. Peak memory did not improve.

No timestep, relative accuracy, reaction, absorption, scattering
or transfer settings changed. The runs matched every recorded block
and shell iteration, material prediction, verification, Newton and
GMRES count, transfer count, energy residual and accepted duration.
Independent readers compared both clock words and the full decoded
state including the controller and angular data in every checkpoint.
All stage datasets matched exactly. The [history replay](reuse/history.csv)
also recovered each accepted angular digest.

For the next coupled experiment prefer this optimization with the
full LW solver accuracy. It addresses repeated work even when
radiation has to stay precise. Its evidence is limited to this
four-step fixed-grid window. Test other optical depths, changing
sources and continuation before enabling it by default. The LW
stopping rule and this cache were not timed in combination. Their
savings overlap because both can avoid the same ray sweeps.

The [reproduction instructions](reproduce.md) include an independent
comparison against the ordinary predictor and a check of the
[recorded transport](reuse/transport/intervals.csv). The
[cached output archive](cached.tar.gz) has SHA-256
`f173213db587a2e50182e344a29d087ab10ab99c41102f3da25f4bb550be01d0`.
