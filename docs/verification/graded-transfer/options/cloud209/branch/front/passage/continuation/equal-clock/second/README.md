# Further timestep refinement over 200,000 s of accretion

Run 110 and the [tighter replay](../tight/README.md) each retained their
own state at 136594465467000 s. Both reached 136594465667000 s with
zero low clock word. Compare the [endpoint norms](state.csv),
[profiles](profiles.csv), [diagnostics](diagnostics.csv) and [integrated
work and energy](work.csv). Units and array indices follow the
[first interval](../README.md).

The largest face velocity difference dropped from 2284 to 99 cm/s.
Peak absolute temperature differences dropped from 9.37 K to 0.85 K.
Both select the shock at 1.873 solar radii. The IR flux difference
at face 119 is still 6339 erg cm⁻² s⁻¹. Integrated H₂ escape agrees
within 8.0e−13 relative. Summed absolute total energy imbalance
increased from 5.76e36 to 1.18e37 erg on refinement. The two tests
check different budgets. See the [three-way comparison](../../../../chemistry-clock/advance/README.md)
for chemical and shock timing.

Do not use the wall times to infer intrinsic speed. The tight worker
lent its CPU slot during steps 1376, 1380, 1381 and 1382. The observer
includes these pauses and all startup costs within timed steps.
Counts and physical durations cover every accepted step.

## Reproduction

Use original solver f441d875, the original managed run roots and fresh
prefix and output directories. The logs included here cover this interval
only. The comparison verifies the logs against solver history, checks
the exact start and end clocks, and validates stage energy quadrature.

```sh
d=docs/verification/graded-transfer/options/cloud209/branch/front/passage/continuation/equal-clock
python3 -B scripts/cloud_prefix.py "$tight" 1606 "$prefix" --parent "$run110" --trial-rtol 0.000078125 --extend
PYTHONPATH="${d}:scripts" python3 -B - "$tight" "$run110" "$d/second" "$out" <<'PY'
from compare import compare_pair
from pathlib import Path
import sys
t,b,logs,out=map(Path,sys.argv[1:])
compare_pair(("tight",t,logs/"observertight.csv",1606),
             (110,b,logs/"observer110.csv",1287),out,
             target=136594465667000.,starts=(1224,1092))
PY
```
