# Work to reach the Run 56 step 90 age

The [control](control.csv) and Run 57 share the same time at step
34. Compare total work from there through a target of 4,345,393.20 yr,
the previously [reported Run 56 state](../../z19-wide/README.md).
Steps 91 and 92 of Run 57 lie on either side. Count complete solves
only. Each total excludes early compilation. There is no interpolation
of the state or allocation of a fraction of a solve.

| Through step | Age (yr) | Central T (K) | Timed solves (s) | Newton iterations on accepted attempts | GMRES iterations | H₂ transfers | Steps with retries |
|---|---:|---:|---:|---:|---:|---:|---:|
| Run 56, 90 | 4,345,393 | 471.60 | 822.40 | 722 | 10,556 | 224 | 5 |
| [Run 57, 91](lower.csv) | 4,344,882 | 464.50 | 869.66 | 859 | 13,336 | 226 | 4 |
| [Run 57, 92](upper.csv) | 4,345,991 | 480.21 | 904.11 | 889 | 14,060 | 231 | 4 |

Even at the earlier endpoint, Run 57 used 26% more linear iterations.
The number of transfers rose by less than 1% there. A count alone
cannot identify the time spent in line transport or isolate one solver
change. The shared machine also ran validation jobs.

## Where did the extra iterations occur?

On steps 35–72 GMRES totals were 908 and 972 respectively. Later,
the [Run 56 solver](../../z19-wide/origin/solver.csv) spent 5,399
iterations on 13 steps without a retry and 4,249 on five steps with
retries. The [Run 57 solver](solver.csv) spent 7,910 on 16 steps
without a retry and 5,178 on four with retries. Even excluding step
92, 7,186 iterations were spent on steps without a retry in that
second interval. The largest single count is 2,064 on step 88, which
includes one failed Newton attempt. These totals count all work on
retried steps. They cannot separate failed and successful attempts.

## What state did Run 57 reach?

At step 92, [three-body production](central.csv) supplies 99.03%
of central net H₂ formation and [51.31% by volume integration](integrated.csv).
Only 0.891% of central hydrogen nuclei are molecular. The largest
[step duration](acoustics.csv) here spans 4.12 local free-fall
times at the final central density of that step. These data are
for diagnostics, with no claim of convergence. The [fixed origin](core.csv)
remains at radius zero. Its velocity is nonzero throughout steps 73–92,
with a maximum magnitude of 2.80e−28 cm/s or less. The separate
[constraint replay](../boundary/README.md) covers only steps 71–72.

## Repeat

Use the [same inputs](../README.md) and two empty output directories.
REF holds the verified Run 56 prefix. Use the high and low components
together in the solver records when checking the age bracket.

```sh
set -eu
d=docs/verification/z19-density
b=docs/verification/z19-wide
python3 -B scripts/cloud_prefix.py "$OLD" 90 "$REF" --extend
cat "$b/first/prefix.sha256" "$b/crossing/prefix.sha256" "$b/origin/prefix.sha256" | cmp - "$REF/prefix.sha256"
python3 -B scripts/cloud_prefix.py "$RUN" 92 "$OUT" --extend
cat "$d/startup/prefix.sha256" "$d/continuation/prefix.sha256" "$d/crossing/prefix.sha256" "$d/origin/prefix.sha256" | cmp - "$OUT/prefix.sha256"
python3 -B scripts/red_reversal.py "$RUN" 92 --core --z19 --report-origin > "$OUT/core.csv"
python3 -B scripts/cloud_line_budget.py "$OUT" > "$OUT/lines.csv"
for f in solver diagnostics conservation radiation_budget h2_stages core lines
do
  awk -F, 'NR==1 || $1+0>=73' "$OUT/$f.csv" | cmp - "$d/origin/$f.csv"
done
python3 -B scripts/cloud_acoustics.py "$RUN" 73 92 | cmp - "$d/origin/acoustics.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 73 92 | cmp - "$d/origin/central.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 73 92 --zone integrated | cmp - "$d/origin/integrated.csv"
python3 -B scripts/cloud_cost.py "$REF" 34 90 | cmp - "$d/origin/control.csv"
python3 -B scripts/cloud_cost.py "$OUT" 34 91 | cmp - "$d/origin/lower.csv"
python3 -B scripts/cloud_cost.py "$OUT" 34 92 | cmp - "$d/origin/upper.csv"
python3 -B scripts/cloud_cost.py "$OUT" 72 92 | cmp - "$d/origin/cost.csv"
```
