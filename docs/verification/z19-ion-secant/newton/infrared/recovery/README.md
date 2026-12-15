# When the fresh endpoint retry must run

The [solver implementation and paired tests](solver/README.md)
repeat the two cases on `085e20cc`. The experiment below uses a
separately instrumented copy of the earlier solver.

The [earlier test](../README.md) can save a repeated solve at
595. Here the same guard must retain recovery. Use a deliberately
injected rejection on a copy of step 594 after the first BDF
endpoint has converged, including line closure and the infrared
test. The original step did not fail. No injected state is used
for subsequent evolution.

Both tests start independently from the verified checkpoint at
593 with cold line caches. Each applies the synthetic rejection
once at the same point. One always repeats the endpoint. The
other asks the guard.

| Material solves | Role | GMRES iterations |
|---|---|---:|
| 1 and 2 | Trapezoidal stage | 48 |
| 3 and 4 | Endpoint before rejection | 50 |
| 5 and 6 | Fresh recovery | 47 |

Only solve 3 starts with the previous stage's preconditioner.
The first update was accepted. Solve 4 starts fresh after the
H₂ transfer. Later iterations can also reuse matrices within
a solve. The [guard](guard/fallback.csv) still remembers the
earlier cross-stage update after solve 4. The [control](control/linear.csv)
and [guarded trial](guard/linear.csv) each take 18 Newton iterations,
145 GMRES iterations and nine transfers. All nine corresponding
tables agree exactly apart from elapsed times. The [seven
checks](replay.log) include exact agreement of the two recovered
Julia states, including the controller. Both have the original
accepted duration and two-part clock. Neither recovered state
is bitwise identical to the ordinary step that succeeded without
fallback.

This verifies the bookkeeping for a rejection after a successful
refresh. It does not measure the rate of such failures or exercise
a changed energy row, species lift, or interrupted line solve.
The guard in this test remains experimental.

## Reproduction

Use the [step 595 setup](../README.md) with d set to the pinned
prefix through 595, solver S at `7dafa1ed` and a fresh output path.

```bash
rcv="$OUT/recovery"
"${j[@]}" test/test_endpoint_recovery.jl "$TABLES" "$Y" "$d/prefix.sha256" "$rcv"
python3 -B - "$rcv" <<'PY'
from pathlib import Path
from csv import DictReader
import sys
p=Path(sys.argv[1])
def read(name,arm):
    with (p/arm/name).open() as f:
        return [{k:v for k,v in row.items() if k!='elapsed'} for row in DictReader(f)]
for file in sorted((p/"control").glob("*.csv")):
    a,b=[read(file.name,key) for key in ("control","guard")]
    assert a==b, file.name
    print(file.name,len(a))
s=read("linear.csv","guard")
assert [int(x['solve']) for x in s if x['iteration']=='1' and x['reuse']=='true']==[3]
PY
```
