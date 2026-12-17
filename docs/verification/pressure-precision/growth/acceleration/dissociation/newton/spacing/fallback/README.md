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

## Revised exchange arithmetic

[Candidate trace](candidate/candidate245.tar.xz) · [Comparison](candidate/cost.csv)

Start at the identical step 244 state with the integrated exchange
arithmetic at `2054d8d70e367c8b9e58eea68afe8d6aa780eb51`.
The candidate takes the full 513.541605 s proposal with TR-BDF2.
It uses 44 GMRES iterations across seven converged Newton calls,
three failed gas checks, five line transfers and one cache reuse.
Neither the original nor the candidate has an update or residual
failure specific to the LW group. In the candidate the largest
curvature estimate is 0.02881 from IR in shell 41. The LW maximum
is 3.43 × 10⁻¹⁰ in shell 15.

The candidate's maximum integrated shell radiation residual relative
to stored radiation energy is still 23.82 in shell 5, group 1.
The total energy imbalance is 2.65 × 10³⁴ erg, about 2.32 × 10⁻⁵
of the boundary work. The two runs land at **different times**.
Their work counts test the cost of this proposal. They cannot measure
the accuracy of the state or predict the overall speedup.

The [shorter proposal](half/README.md) exposes a separate failure
in shells where the temperature equation represents gas energy directly.
It also compares uninstrumented runs with this trace.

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
(cd "$d/candidate" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/candidate/candidate245.tar.xz" -C "$work"
# Use the integrated X candidate with the original J manifest.
julia --startup-file=no -t1 --compiled-modules=existing --project="$X" \
    test/thermal_retry_trace.jl "$a/original" "$LIT" "$work/new245" 245
for t in "$work/candidate245" "$work/new245"; do
    python3 -B test/check_exchange_fallback.py "$a" "$t" | cmp - "$d/candidate/cost.csv"
done
h5diff -q "$work/candidate245/ck/ck_000000245.h5" "$work/new245/ck/ck_000000245.h5"
```
