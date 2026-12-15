# Crossing the interval of the infrared timestep collapse

A separate trial from Run 63 step 580 to the exact clock of step
741 covers 6,960,911.733 seconds. The [original](../../../cliff/README.md)
has a radiation failure at this time. The [distributed
coupling](../README.md) reaches the comparison time with no
solver rejections and five time error retries. It gives a different
radiation field. No data from the trial enter Run 63.
The [subsecond replay](restart/README.md) checks the saved
history and identifies a remaining short-step energy problem.
The [full proposed step](proposal/README.md) crosses the last
Run 63 clock without the 18 comparison caps. The
[continuity check](restart/mass/README.md) measures the loss of
mass increments in the short-step experiment.

## Work, conservation and the comparison clock

| Quantity | [Archived](baseline.csv) | [Distributed](sequence.csv) |
|---|---:|---:|
| Accepted steps | 161 | 33 |
| Solver rejections | 30 | 0 |
| Error rejections | 12 | 5 |
| Newton iterations on accepted attempts | 1,089 | 293 |
| GMRES iterations including retries | 8,622 | 2,585 |
| New H₂ transfers | 707 | 172 |
| Escaped H₂ energy (erg) | 1.331110 × 10⁴³ | 1.331105 × 10⁴³ |
| Sum of absolute imbalances / total escaped H₂ energy | 5.27 × 10⁻⁷ | 2.43 × 10⁻⁷ |
| Peak individual absolute imbalance / that step's escaped H₂ energy | 0.120% | 0.613% |

The short-step peak in the trial occurs at 611. Small integrated
imbalance does not guarantee accurate energy accounting in every
shell or on a single step. [Time inside the stepper](cost.csv)
totals 1,559 s including 366 s of compilation with peak resident
memory 6.49 GB. Archived warm steps totaled 4,850 s. A 70.0%
reduction in GMRES work is reproducible from the counters.
Compilation, logging, concurrent load and line cache state differ.

All 15 trial checkpoints through local step 595 agree with the
[earlier replay](../early/sequence.csv) dataset for dataset. These
local numbers do not refer to archived steps at the same index.
After that the free proposal of 243,574 s exceeds the remaining
207,611 s. **Each of the final 18 trial durations comes from
the comparison clock.** Rounding the remaining interval to a
single duration misses the low part of the target on the first
17 of them. The harness halves that interval until it can hit both
parts exactly. The last two steps are each about 1.584 s. The
largest normalized time error on these 18 steps is 0.138 and
all passed on the first attempt. These caps cost 555 GMRES
iterations. The comparison does not determine the natural
timestep of an unconstrained trajectory beyond this clock.

## Changes in the solution

All 76 [recorded stages](coupling.csv), including discarded time
error attempts, have positive directional intensities and satisfy
both power inequalities across 100 shells. The peak annular ratio
is 0.999801 rounded up. Reintegrating 333,300 [stored
directional means](states.csv) agrees within 5.05 × 10⁻¹⁴ on
the scale defined in the [method](../README.md).

At the [common time](changes.csv) shell 28's group 1 energy rises
from 0.003256 to 0.083831 erg cm⁻³, a factor of 25.75. Its H₂
fraction drops from 0.88499 to 0.88184. The largest temperature
change is +52.44 K in shell 27 (1.11%). The largest relative
density change is 0.144% in shell 26. Shell 27's small H₂
fraction changes by 11.0% relative. The final shell 28 power ratios
are 0.8103 and 0.1963. The [archived values](../../../cliff/README.md)
are 19.87 and 2.88. The original control and the trial have followed
different paths since 580. This comparison cannot by itself decide
whether the original 0.24 s variation was physically resolved.

For both final stages, [subdividing the annuli](angular.csv)
into 64 at fixed inputs gives a peak absolute change of
1.91 × 10⁻⁵ in the pressure ratio. The [source
test](gradient.csv) still finds a negative extrapolated interface
source for every stage. The [analytic limitations](../pressure/README.md)
of the angular shape remain relevant.

## Checks

Follow the [refinement protocol](../README.md#refinement-protocol)
for the independent comparison clocks and the through759 prefix.
Use the original 580–599 trial directory for l. Check the hashes
in [files.sha256](files.sha256) only against the retained local
outputs. Repeat runs should compare HDF5 datasets.

```bash
for i in {581..595}; do h5diff -q "$l/trial-$i.h5" "$longer/trial-$i.h5"; done
python3 -B scripts/cloud_ir_gradient.py "$longer" 8 32 128 > "$longer/check/gradient.csv"
python3 -B scripts/cloud_ir_subdivide.py --summary "$longer" 1 100 1,4,16,64 75 76 > "$longer/check/angular.csv"
PYTHONPATH=scripts python3 -B - "$longer" <<'PY'
import sys
from pathlib import Path
from cloud_boundary_work import records
from cloud_prefix import clock_after
from refinement_cost import remaining, stamp

rows = list(records(Path(sys.argv[1])/"sequence.csv"))
goal = stamp(rows[-1],"time")
assert len(rows)==33
for i in range(15,len(rows)):
    row = rows[i]
    prev = stamp(rows[i-1],"time")
    dt = remaining(prev,goal)
    split = clock_after(prev,dt)!=goal
    assert split==(i+1<len(rows)) and float(row["proposal_s"])>dt
    assert float(row["dt_s"])==float(row["cap_s"])==dt/(2 if split else 1)
PY
```

Sum the same columns as in the [earlier window](../README.md)
with the end step changed to 741 and the through759 ledger.
