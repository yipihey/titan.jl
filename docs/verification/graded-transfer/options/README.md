# How often does gas evolution require another H₂ transfer?

Both original runs use secant iteration with LTE population starts.
In [accepted histories](windows.csv), steps 271–310 used 359 transfers
on each grid, 319 gas solves and 99 secant predictions. GMRES counts
were 2,619 and 2,621. No steps were rejected. Initial local thermal
defects reached about 0.0051, against a 1e−6 closure requirement.
In the 101-shell run the next 105 steps needed 1,425 transfers without
a retry. This identifies a regime of slow gas and line convergence
that occurs on both grids before the [hot core](../../collapse-clock/front/README.md).

Transfers and GMRES include attempts. The Newton column counts the
accepted attempt. Stage gas solves and predictions describe accepted
stages. Secant requests one starting field per stage plus a refresh
after each gas solve that passes the held-field check. Count cache
hits as requests. On steps without rejections the difference between
gas solves plus two and total requests counts repeated gas solves
before refresh. There were two such repeats at step 412 and 70 on
retry-free steps within 560–820. This accounting assumes the original
secant method. A midpoint prediction can replace a starting request.

## Matched single steps

Each row uses fresh workspaces. The cold and warm controls each
reproduced the entire archived state by Julia `isequal`. The initial
transfer is normally cached during a continuous run. Exclude the
compilation-heavy cold call from timing comparisons. The order was
cold, local population start, midpoint prediction, both, warm control.
These are single timings, sensitive to machine load.

| Trial | 137 shells, step 310 | 101 shells, step 820 |
|---|---:|---:|
| Warm control | 62.22 s | 25.72 s |
| Local population start | 56.79 s | 24.29 s |
| Midpoint prediction | 53.04 s | 24.24 s |
| Both | 46.94 s | 21.49 s |

At [310](310/work.csv) the midpoint estimate reduced the endpoint
[first thermal defect](310/stages.csv) from 0.00384 to 0.000223.
The endpoint needed five gas solves instead of six. The initial endpoint
sweep was also avoided. Transfers fell from 14 to 12, Newton iterations
from 32 to 26 and GMRES iterations from 124 to 97. Starting intermediate
population iterations from updated colliders reduced time within
transfers. The combined [temperature difference](310/states.csv)
peaked at 1.22e−5 K. Maximum absolute xH₂ change was 7.44e−11.
Signed energy imbalance changed from −1.36e36 to −4.83e34 erg
against 1.74e44 erg of H₂ escape.

At [820](820/work.csv) the combined controls saved one of six transfers.
Both [stages](820/stages.csv) still needed two gas solves apiece.
The maximum [temperature difference](820/states.csv) was 3.82e−11 K.
Signed energy imbalance changed from −2.786e33 to −2.790e33 erg
against 9.56e38 erg of H₂ escape. These local comparisons do not
validate the physical model or establish accumulated trajectory error.

## Adaptive continuation and checkpoint replay

From step 309 on the original 101-shell grid, evolve to a scheduled
output halfway through archived step 313. This avoids imposing a
nearly zero last step if a trial changes the free proposals slightly.
The control reproduced checkpoints 310–312 exactly. The two paths
advanced the same 1.310500347e9 seconds with independent intermediate
[clocks and work](interval/steps.csv).

| Four accepted steps | Secant | Midpoint plus local start |
|---|---:|---:|
| Transfers | 52 | 43 |
| Newton iterations | 116 | 98 |
| GMRES iterations | 470 | 386 |
| Maximum line closure defect | 8.014e−8 | 8.021e−8 |
| H₂ escape (erg) | 6.06062316e44 | 6.06062320e44 |
| Signed energy imbalance (erg) | −3.119e36 | +2.695e36 |
| Wall time for last three steps only (s) | 90.33 | 66.48 |

The warm portion took 26.4% less time. Each path excluded its first
call to avoid compilation bias. A fresh workspace and reloaded
accelerated checkpoint at step 311 reproduced both later states
exactly, including the short last interval. This was a same-process
restart. It required one additional transfer to recreate the cache.
The [endpoint comparison](interval/profiles.csv) covers every shell
and its outer velocity. Maximum differences were 2.34e−9 relative in
density, 8.27e−6 K, 5.23e−4 cm/s, 6.17e−10 in xH₂ and 2.30e−9 in
level population fraction. These are measured differences rounded up.

Use both options for further controlled trials. The current results
are short replays on fixed grids. They do not bound long-term drift
through protostar formation. Neither original trajectory changed.

## Reproduce

Use the audit checkout for scripts, the original archived projects
SRCF (471c4992) and SRCJ (c345dfc6), F and J for Runs 106 and 107,
LIT for the verified tables and an empty OUT. The source revisions
differ in grid initialization. These tests isolate the predictors
without the later population sweep optimization.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -B scripts/graded_line_work.py "$F" "$J" > "$OUT/windows.csv"
julia --project="$SRCJ" --startup-file=no --compiled-modules=existing scripts/graded_line_options.jl "$LIT" "$J" "$OUT/310" 310
julia --project="$SRCF" --startup-file=no --compiled-modules=existing scripts/graded_line_options.jl "$LIT" "$F" "$OUT/820" 820
julia --project="$SRCF" --startup-file=no --compiled-modules=existing scripts/graded_line_interval.jl "$LIT" "$F" "$OUT/interval"
python3 -B test/test_graded_lines.py
```
