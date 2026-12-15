# Run 63 from the initial z = 19 cloud

**Diagnostic only.** Run 63 stopped at step 759 on the wall budget.
Shell 28 already exceeds [two infrared power bounds](newton/infrared/faces/README.md)
at 595. A [matched-time transport experiment](newton/infrared/faces/matching/README.md)
removes the five successive solver retries through the clock of 599.
It changes local radiation energy substantially. It is separate from
the archived run. The later [timestep collapse at 741](newton/infrared/cliff/README.md)
involves the same shell and radiation group.
The [extended replay](newton/infrared/faces/matching/through741/README.md)
reaches that exact time with 2,585 vs 8,622 GMRES iterations.

An [early light travel benchmark](newton/infrared/faces/matching/through741/proposal/fit/bath/README.md)
reproduces all 23 initial checkpoint datasets and isolates a separate
error in the arrival of excess infrared radiation. Shortening the steps
on the same grid increases that error near the first crossing.
An [offline characteristic solution](characteristics/README.md)
recovers the arrival signal from recorded sources on both schedules.
The [coupled test](characteristics/coupled/README.md) advances the
gas with bounded angular histories. [Run 66](characteristics/coupled/restart/README.md)
tests a restart in the streaming regime at step 40. Its [continued
trajectory through 96](characteristics/coupled/restart/through96/README.md)
includes the binary replay, two exact Newton failure traces and
an [equal-time test of the growth rule from 5c940226](characteristics/coupled/fluence/retries/README.md).
The [step 110 continuation](characteristics/coupled/restart/through110/README.md)
advances the original solver to 4.35 Myr.

This calculation starts at zero from the [Run 60](../z19-gravity-time/README.md)
initial profile. It uses the same fitted core, 100 Eulerian shells,
20,000 solar masses of gas, static dark matter, coupled line transfer,
CIA, transient infrared group, gravity work and convection. There is
no restart from a different solver or from the separate diagnostic
chemistry trials. The numerical changes in solver
`7dafa1ed41e8c15c987782523e3d5d6bf12e268e` include the [production
direction correction](../z19-gravity-time/candidate/hot/helium/release/README.md),
the [H₂ secant predictor](../z19-gravity-time/candidate/hot/helium/step266/README.md)
and per-stage work accounting. The predictor is opt-in. Its final
gas solve must use an unmixed line field. No convergence threshold
or physical input was changed.
The [step 64 investigation](growth/README.md) isolates the first
numerical difference and checks timestep proposals through 88.
The [Newton replays](newton/README.md) distinguish the failures at
98 and 105 from the high accepted count at 106. They also identify
an unresolved gas energy defect despite converged line refreshes at 97.

The [timestep review through step 327](timesteps/README.md) covers
the first candidate surface, chemistry and convection checks, and
matched-time trials of compression and collapse-time proposals.
The [combined growth review](timesteps/turns/README.md) compares
641 controller decisions through step 759.
The [longer screen](timesteps/late/README.md) checks 288 proposals
through step 519 against the actual next attempt. All six steps
that the Newton thresholds of `5c940226` would definitely have
shortened passed on the first attempt. The Eulerian compression
rule would have acted once, before the retry at step 277.
The [shock refinements](timesteps/late/refinement/README.md)
resolve the effect of subdividing three chemistry-limited steps.
The [first network threshold crossing](nuclear/README.md) is off
centre. The power is negligible. The same check extends the
controller survey and verifies explorer nuclear totals through 583.
The [infrared rejection at 595](newton/infrared/README.md) occurs
after gas and line convergence. A guarded replay of the fallback
idea in `5c940226` saves 75 GMRES iterations and three transfers
while reproducing both accepted states exactly.

The [H₂ ray benchmark](ray-support/README.md) checks a faster
formal solution against the same profiles and coupled checkpoints.
The [molecular controller study](newton/secant/molecular/README.md)
compares work and timestep oscillations through the clock at 399,
then screens additional proposals through 452.
The [shock heating audit](shock/README.md) checks the work of
artificial viscosity in 46,000 shell samples and separates changing
core membership from changes in pressure and gravity through 460.
The [199-shell comparison](199/README.md) starts independently at
z = 19 and tests all common faces through the first 34 steps.
Its compression wave at 463,500 years involves many shells.
The later [cold shell](199/cold/README.md) and its
[pressure test](199/cold/pressure/README.md) identify a problem
with the equilibrium parcel assumption in diffuse gas.
The [subkelvin plateau](199/cold/decline/hd/README.md) traces
the return to longer timesteps to HD heating outside the fit range.
This finer run is a separate diagnostic.
The [hot-core source checks](conditioning/README.md) use matched
Newton traces and local chemistry at 128, 256 and 512 bits.
At 460 the central raw H₂ source has the wrong sign relative to
both the kinetic and conservation estimates.

## Startup through 1,370.415 years

All 24 [checkpoints](startup/prefix.sha256) match Run 60 exactly
in the state and metadata groups. The only configuration difference
is `solver.h2_iteration = "secant"`. The independent [comparison](startup/paired.csv)
uses both parts of each clock and recomputes the integrated line
energies. The [first and last states](startup/states.csv) include
the chemical and radiation arrays. The maximum absolute temperature
difference between shells one and two during startup was
1.062 × 10⁻¹⁰ K. This measurement concerns startup only.

* All 23 accepted steps used TR-BDF2 with 177 Newton and 293 GMRES
  iterations and no retries. All [46 stages](startup/h2_stages.csv)
  used one gas solve. There were no predictions. The two [closure
  measures](startup/closure.csv) remained below 10⁻⁶.
* The integrated escaped H₂ energy was 3.3313 × 10⁴³ erg.
  The sum of absolute step energy imbalances was 6.214 × 10³⁵ erg.
  These equal the original startup results. They say little about
  the chemistry in the much denser hot core.
* [Step timing](startup/cost.csv) includes 304.3 s in the first
  step including compilation and 100.2 s in the next 22 on a shared
  host. Peak process RSS was 6.45 GB including compilation. These
  timings exclude initialization before the first step.
* At the first stop, a mobile browser checked 24 frames and all
  22 H₂ histories against the solver CSV files through the public
  route. This includes the new stage counts and thermal mismatch
  locations. The older Run 60 also passed the 12 available histories
  across 665 frames on loopback.

The [startup status](startup/status.toml) records an imposed time
target. A separate process continued from checkpoint 23. The
calculation is experimental. The [production checks](../z19-gravity-time/README.md)
still have four open failures and the [hot-core kinetic audit](../z19-gravity-time/candidate/hot/helium/sources/README.md)
shows why even a small global imbalance cannot validate net chemistry.

### Derivative checks on the Run 63 solver

With the [additional derivative tests](../production-slopes/README.md)
from `cdef0fca`, solver `7dafa1ed` passed [518 of 518 checks](tangents.txt)
in 9m31s. The two-step cloud fixture uses analytic H₂ cooling. At a
limiter switch the derivative along the selected branch can differ
from a finite difference crossing the switch. Over two directions,
the worst best relative errors along the selected branches were
1.36 × 10⁻⁸ for E₁, 4.55 × 10⁻⁹ for F₂ and 1.27 × 10⁻¹² for F₄.
The original cloud discrepancies across switches remain visible.

On the prescribed front with convection, two cancellation-sensitive
rows passed the componentwise check. With convection off the original
thermal discrepancy was 6.51 × 10⁻⁹. After extrapolating out cubic
error, the largest best error over four directions was 1.83 × 10⁻⁹
and the largest adjacent-pair error was 2.33 × 10⁻⁹. These local
checks leave the original four failures on record. They do not test
the accuracy of H₂ iteration in the live cloud.

For a repeat use the solver environment below. Set TAN to a clean
checkout of `cdef0fca` and use an unused scratch directory.

```bash
export TITAN_GATES_SCRATCH="$OUT/tangents"
mkdir "$TITAN_GATES_SCRATCH"
unset TITAN_GATES_ONLY
(cd "$S" && julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S" \
  -e 'using Titan, LinearAlgebra
      @assert pkgdir(Titan)==pwd() && Threads.nthreads()==BLAS.get_num_threads()==1
      include(ARGS[1])' "$TAN/test/test_production_gates.jl")
```

## Continuation from checkpoint 23

All 47 state and metadata groups through [step 46](continuation/prefix.sha256)
match Run 60. The cloud advanced 655,195 years from initialization.
The [restart cost](continuation/cost.csv) was 348 s on step 24 and
101 s over the next 22 steps. The [cumulative comparison](continuation/paired.csv)
includes both cold starts except for the first step in the timing column.

The [public data requests](continuation/restart.jsonl) decoded the
complete 24-frame startup, then reused the exact preceding bytes at
steps 24 and 25. The two new 53,200 byte profiles required 20,631
and 20,612 bytes on the wire. A [phone-sized browser](continuation/live.jsonl)
also checked the complete profiles after two automatic refreshes.
It first observed 33, then 39, then 46. The last update reused
2,128,000 bytes and transferred 111,288 compressed profile bytes.
The SHA-256 digest of each reconstructed binary stream matched the
solver export through the corresponding frame. These measurements
exclude HTTP headers. The browser record logs the other responses
separately.

## Reproduction

Use the [Run 60 environment](../z19-gravity-time/README.md), one
Julia thread, one GC thread, single-threaded numerical libraries,
Julia 1.12.6 with existing compiled modules and optimization level 2.
Set S to the clean solver checkout above, Y to a fresh directory,
Z to the archived Run 60 and TABLES to the same v1 tables. Run
the checks from the verification checkout.

```bash
set -eo pipefail
"$S/bin/titan" run z19 --cloud-msun 20000 --nz 100 --rtol 0.005 \
  --compatible-gravity-work --h2-tables "$TABLES" --cia --transient-ir \
  --support-msun 72.48364088190752 --h2-iteration secant --every 1 --snap 1 \
  --steps 128 --wall 2400 --until 43247019539.667015 --out "$Y"
base=docs/verification/z19-gravity-time/startup
old=docs/verification/z19-density/startup
d="$OUT/ion-start"
python3 -B scripts/cloud_prefix.py "$Y" 23 "$d" --extend
python3 -B scripts/abn02_initial.py "$Y" | cmp - "$old/initial.csv"
python3 -B scripts/red_reversal.py "$Y" 23 --core --z19 > "$d/core.csv"
python3 -B scripts/cloud_cost.py "$d" 0 1 23 > "$d/cost.csv"
python3 -B scripts/cloud_line_budget.py "$d" > "$d/lines.csv"
python3 -B test/check_secant_cloud.py "$Z" "$base" "$Y" "$d" "$d/check"
# The original second segment stopped at 327 on its wall budget.
# For a deterministic restart location on another machine, use
# --steps 304 from checkpoint 23 with sufficient wall time.
"$S/bin/titan" resume "$Y" --h2-tables "$TABLES" --every 1 --snap 1 \
  --steps 1024 --wall 14400 --until 2.840184e14
# After verifying the clean wall-budget stop at 327 the original
# run used this same resume command a second time.
```

Use a new digest list for a repeat. Paths, timestamps, costs and
container hashes can change. The check uses numerical datasets,
ledger identities and work counts. For a stationary explorer
snapshot, use `node test/explorer_stages.cjs "$url" "$Y"` with a
link selecting this run, Playwright and Chromium.
During the continuation, use `node test/explorer_cloud_live.cjs "$url" "$Y"`
to observe two automatic refreshes. Frame counts depend on when the
monitor starts. For the second numerical comparison, repeat the
prefix and core checks through 46 on both paths in fresh directories.
Pass those two prefixes to `test/check_secant_cloud.py`.
