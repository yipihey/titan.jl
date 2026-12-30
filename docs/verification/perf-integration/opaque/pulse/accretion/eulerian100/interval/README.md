# Adaptive gravity-work trial from screened step 7160

The split kept shell 133 warm but changed the radiation field substantially.
Keep it experimental. At the control's step 7214, the trial's bracketing
steps 7349 and 7350 give the following values. These are stored samples,
not error bounds. A short pulse could lie between samples.

| Quantity | Thermal control | Split before | Split after |
|---|---:|---:|---:|
| Elapsed seconds | 991044 | 974831 | 991763 |
| Shell 133 gas temperature (K) | 5.43 | 207.35 | 207.92 |
| Shell 129 gas temperature (K) | 4654 | 8899 | 8903 |
| Shell 129 IR optical depth | 1.23 | 54949 | 55430 |
| IR luminosity entering shell 131 (solar) | 374 | 29.51 | 29.76 |
| All groups entering shell 131 (solar) | 1708 | 216 | 217 |
| Peak inward velocity (km/s) | -43.59 | -43.04 | -43.04 |
| Mass at peak infall (solar) | 0.447420 | 0.447395 | 0.447420 |

Luminosities use outward flux times spherical area without advective work.
The optical depth estimate uses exported group 1 extinction in cm²/g
(recovered from Float32 log opacity), density and shell width. The mesh
is fixed. The similar enclosed mass hides a major difference in the shock
and precursor. Test shock convergence at finer resolution and compare
independent force and energy budgets before selecting a work formulation.

The thermal control took 54 steps through 7214. The split took 190 to
first pass that clock, with seven accuracy retries. The control then took
seven accuracy retries at 7215 alone. The split reached the exact target
after 191 steps and 993790.145 simulated seconds. Raw solver wall times
include restart overhead and possible process pauses. Do not use these
as isolated kernel timings. The two matched windows exclude the pause
in control step 7215. Peak reported relative energy imbalance stayed
below 2.2e-20 in both windows. This does not establish local accuracy.

delays.csv tracks first downward luminosity crossings relative to face 145.
At face 170 the light travel time is 290053 s. The IR 200 solar luminosity
level lags by 276785–285696 s and the optical 750 level by 218927–225401 s
using step brackets. Linear interpolation supplies point estimates.
Levels shift as amplitude and shape evolve. These timings cannot establish
a propagation speed. An independent radiation pulse benchmark is needed.

## Reproduction

Use science-work-split at b899259f with one Julia and BLAS thread.
REF is the screened 9dabf9be archive, LIT the same line data directory,
and TRIAL a new directory. The first process reached its wall budget at
7322 and verified exact reload. Resume only if short of the target.

    julia --startup-file=no --gcthreads=1 --project=. --compiled-modules=existing scripts/research/split_interval.jl "$REF" "$LIT" "$TRIAL"
    julia --startup-file=no --gcthreads=1 --project=. --compiled-modules=existing scripts/experiment.jl resume "$TRIAL" - 100 -1 default 0.03 140 6200 1 1 136594683332000 "$LIT" "" false

From science-perf-integration with Python 3.11 and HDF5 tools, set D to
the parent of this folder and OUT to a fresh path. The archives stay local.
The script verifies the parent hash, initial state, controller, metadata,
boundary, single configuration change, exported histories and clocks.

    PYTHONPATH=scripts python3 -B "$D/split_interval.py" "$REF" "$TRIAL" "$OUT" 7351
    PYTHONPATH=scripts python3 -B "$D/pulse_delay.py" "$TRIAL" 7351 "$OUT/delays.csv"

The final checkpoint SHA-256 is
8278d534f5b0848e03325842da57b9653de91a1be432d6df4ef9caad1a204e72.
