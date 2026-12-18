# Exact IR reuse across a dense cloud restart

**Keep reuse optional.** The fixed-grid mixed solver avoided 202 of
575 infrared transport calls in steps 257–259 of the [Run 67
experiment](../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early260/README.md).
All accepted states and the rejected attempt agreed with the reference.
The warmed integration with reuse took **3.4% longer** in this pair of
runs. The much larger [earlier saving](../reuse.md) came from a
different regime and driver with the native LW predictor.

## Measured work

Start from the same checkpoint at 256 with original solver `7dafa1ed`
and its ordinary radiation treatment. Retain all original tolerances,
the H₂ transfer and the adaptive controller. Three accepted steps
advance 113,204.82 s. The central temperature at 257 is 5,862 K.
The [transport intervals](checked/transport/intervals.csv) have
maximum face optical depths ranging from 9.57 × 10⁵ to 7.22 × 10⁷.
Each face uses the mean optical depth of the two adjacent shells.

| [Work](checked/work.csv) | Step 257 | Step 258 | Step 259 |
|---|---:|---:|---:|
| Original calls | 140 | 300 | 135 |
| Eligible requests | 69 | 150 | 70 |
| Identical responses reused | 48 | 106 | 48 |
| Actual calls | 92 | 194 | 87 |
| Sweeps saved | 144 | 318 | 144 |
| Newton iterations | 15 | 16 | 16 |
| GMRES iterations | 65 | 138 | 59 |
| Original time (s) | 393.60 | 39.53 | 18.22 |
| Reuse time (s) | 391.68 | 40.28 | 19.43 |

The first step includes 373 and 371 seconds of compilation
respectively. Timers on 258–259 recorded no compilation. Over those
two steps cumulative allocations fell 0.66% from 2.427 to 2.411 GB.
Peak process RSS including startup was 7.35 and 7.05 GB. Other
jobs were active. A single pair of timings cannot determine the
sign of a small performance difference.

An [instrumented replay](../../../../test/time_ir_workspace.jl)
recomputed every reused response on the original inputs and verified
the final scatter source, mean and endpoint energies, power, pressure
and scattering seed exactly. It used separate scratch and excluded
the extra work from the solver counters. The [paired timings](checked/timing.csv)
include every hit, with the lookup first. The median lookup took
2.46 µs and the corresponding recomputation 8.20 ms. On steps
258–259 the 154 repeated transports took 1.256 s combined, about
2.2% of the 57.76 s original step timers. This estimates the cost
of the duplicates in a separate process. It excludes the handling
of misses and cannot predict the overall speedup.

The first attempt at 258 failed with an H₂ error score of 1.22147
in shell 6 against 1.2. The LW score was 1.43 × 10⁻¹⁰. Both methods
reduced the step from 43,718.15 to 30,602.70 s. The successful
retry was limited by density. The earlier [LW accuracy
study](../README.md) and this comparison give no reason to relax
the timestep test in this regime.

## Scope and validation

The [one-entry workspace](../../../../scripts/mixed_ir_workspace.jl)
belongs to the stream. It accepts the primal energy view as well
as the primal vectors passed by frozen derivative evaluations. The
key includes the incoming field identity, prepared exposure,
first-stage duration, bath, timestep, stage coefficient, energies,
extinction, incoming source and scattering vector. Array equality
includes the sign of zero. The driver installs a new input and
invalidates its source before reducing the ray history. The
workspace relies on this ownership rule. No cached response supplies
a derivative or diagnostic angular field. Hits return private copies.
The workspace is discarded at each step and absent from checkpoints.

* A fresh ordinary control matched the archived leg. The reuse
  integration matched the control. A new process then restarted at
  257 and recovered 258 and 259, including the rejection, exact
  clock words, controller, gas state, energies, reaction populations,
  angular history and IR work counts. The [bundle records](checked/equality.csv)
  distinguish fresh line transfers from line reuse. The ordinary
  restart recomputes one line transfer at 257. Restarting the reuse
  trial at 257 adds one line transfer at 258. The sum of transfer
  requests agrees in each case.
* Independent [ray reconstruction](checked/history.csv) matched
  the stored fields including all 707,285 retained pieces at 259.
  The [restart replay](checked/restarted.csv) recovered both later
  digests. All 31 workspace checks passed. An altered workspace
  digest with an updated file checksum was rejected before advancing.
* This changes only the single-threaded experimental driver. The
  original solver and archived bundles are unchanged. No new physical
  time was added to the continuous flagship result.

[Reproduction and negative test](reproduce.md) ·
[Run archive](runs.tar.xz) with SHA-256
`4f0d148a4841f7eda3d54c0f1f206d59f6e211339286102c5e784cc9a2332a56`.
