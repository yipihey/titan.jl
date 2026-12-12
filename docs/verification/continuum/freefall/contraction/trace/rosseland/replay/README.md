# Replaying the corrected Rosseland derivative

Each case began at its own unmodified predecessor in the 100-zone
a120310 trial. Revision 5c626c1 includes the [derivative repair](../README.md)
and an observer. It retains the original timestep controller and
nonlinear tolerances. The three replays are separate experiments.

| Step | Original GMRES iterations | Replay | Result |
|---:|---:|---:|---|
| 115 | 869 | 869 | Identical accepted state |
| 148 | 889 | 258 | Accepted the full proposed interval |
| 166 | 2,547 | 2,547 | Identical backward Euler fallback |

All 389 [linear solves](linear.csv) reported finite residual estimates.
One at step 148 reached its iteration limit at a relative estimate of
5.075e−4 against the GMRES target near 1e−5. The [nonlinear solve](finish.csv)
used a Cauchy correction and met its own residual criterion. The first
timing in [the summary](summary.csv) includes compilation and cannot
measure the throughput gain. Cumulative allocation includes logging.

At step 148 the corrected derivative let the solver advance 9.460248e10 s
instead of 2.956328e9 s. This removed five retries, with no change to
the input timestep. The [new endpoint](trial-148.h5) is later than
the control by 9.165e10 s. It lies between original steps 161 and 162.
The rows in [compare.csv](compare.csv) therefore do not give an error
estimate at step 148. A subdivision study must first reach the same
physical time. Neither trial was used to modify the running solution.

At step 166, 67 Cauchy corrections in three failed trapezoid attempts
left peak residuals of 6.905e−5, 3.150e−5 and 1.081e−5. Each was in
the group 3 flux at face 67. Every GMRES estimate there met its tolerance.
See the [residuals](residual.csv) and [iteration history](iteration.csv).
The failure persists with finite derivatives. A looser linear stopping
criterion would not explain this behavior.

Use Julia 1.12.6, one Julia thread and one BLAS thread with the original
table tree and managed trial. The after column of summary.csv is the
hash of the original saved step. Local [output hashes](trials.sha256)
identify the independent replays. HDF5 contents of both matched outputs
were independently compared with h5diff.

```sh
julia -t1 -O2 --compiled-modules=existing --project=. --startup-file=no \
    scripts/trace_cloud.jl "$TABLES" "$OUT" "$CLOUD" 148 166 115 --compare
for step in 115 166; do
    h5diff "$CLOUD/ck/ck_000000${step}.h5" "$OUT/trial-${step}.h5"
done
```

The [matched subdivision study](refinement/README.md) reaches the same time with one to eight requested intervals.
