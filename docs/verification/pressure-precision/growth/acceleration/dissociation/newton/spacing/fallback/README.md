# Run 93 step 245 and the backward Euler fallback

[Reproduction files](fallback245.tar.xz) · [Newton calls](solves.csv) · [Gas energy checks](gas.csv)

The instrumented original solver reproduces both checkpoint datasets,
the accepted step, all work counts and the line, conservation and
radiation records. Each of the 105 calls to Newton converged. Only five
returned states passed the subsequent gas energy test after correction.

| Stage | Newton calls | GMRES | LW row largest during GMRES | Failed gas checks |
| --- | ---: | ---: | ---: | ---: |
| First trapezoidal stage | 25 | 111 | 100 | 24 |
| Half step, trapezoidal | 3 | 13 | 6 | 1 |
| Half step, BDF with reuse permitted | 25 | 114 | 99 | 25 |
| Half step, BDF with fresh preconditioner | 25 | 113 | 100 | 25 |
| Quarter step, trapezoidal | 25 | 107 | 92 | 25 |
| Quarter step, backward Euler | 2 | 16 | 0 | 0 |

The first trapezoid refreshed its line field once, at call 7. The
second reached BDF. The same BDF stage ran twice because the solver
allows a retry without cross-stage reuse. Both trials exhausted the
25-call budget. On the third trapezoid failure the rejection count
was already two, allowing backward Euler at the same 128.385401 s.
The accepted four Newton iterations cover just the final two calls.
The controller's raw 0.0 at fallback means **no error estimate**.
The explorer's performance plot masks that value. The next three
accepted steps use backward Euler by policy. TR-BDF2 returns at 249.

At 397 of 474 linear iterations the largest weighted residual entering
the solve was an LW row. There were zero updates where LW alone
exceeded either the update or residual tolerance. Among the 100 failed
gas checks, subtracting the absolute group 3 contribution at the worst
shell leaves a minimum of 1.0016 times tolerance. This uses the same
[fixed-field bound](../../README.md) as step 195. Group 4 dominates
77 of the 100 failures. Ranking a residual alone cannot tell us which
equation causes a difficult linear solve.

Call 29 has only an input profile. The correction exited before
evaluating a new field. The trace cannot distinguish the early exits.
The row marked tested=False reports that input profile. All other
rows report the corrected profile, even when rejected. The ratios use
the shell acoustic energy and the actual implicit stage duration. The
five gas successes and six stage starts account for eight transfers
and three cache hits.

## Reproduction

Use the [parent setup](../README.md), a fresh work directory and the
original J project. The original folder is a verified step 244–249
slice plus the solver table, mesh count and the two instrumented source
files. The replay folder contains the step 245 diagnostic outputs.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/pressure-precision/growth/acceleration/dissociation/newton/spacing/fallback
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/fallback245.tar.xz" -C "$work"
a="$work/fallback245"
julia --startup-file=no -t1 --compiled-modules=existing --project="$J" \
    test/thermal_retry_trace.jl "$a/original" "$LIT" "$work/trace245" 245
for t in "$a/replay" "$work/trace245"; do
    python3 -B test/check_native_retry_work.py --newton "$a/original" "$t" | cmp - "$d/solves.csv"
    python3 -B test/check_thermal_fallback.py "$a/original" "$t" | cmp - "$d/gas.csv"
done
```
