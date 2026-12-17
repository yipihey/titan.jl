# Can the first linear iteration avoid the angular calculation?

[Paired measurements](results.csv) · [Checkpoints and work records](delayed.tar.xz)

The [early cloud](../managed/README.md) spends more time with the angular
correction even though GMRES takes fewer iterations. Here the first
direction of a fresh solve uses the local band. Only a second direction
triggers construction of the angular response. Each direction retains
its own preconditioned vector. Assembly borrows the second slot before
it is filled, leaving the first intact. Reused bands retain their current
factor if present. The delayed branch checks the full linear residual
and can fall back to the immediate solve. No fallback was needed.
The columns attempts, missed and first_only count delayed trials only.

Both runs start from the same checkpoint in each pair. The first six
use the original accepted duration. The last takes the unrestricted
step 151 proposal. Both modes reproduce their own warmup checkpoint.
Timings exclude the two warmups and represent one pair per case.

| Steps | Assemblies, immediate → delayed | Linear iterations | Step seconds |
| --- | ---: | ---: | ---: |
| 3, 14, 27 | 17 → 7 | 33 → 34 | 18.29 → 16.00 |
| 77, 109, 151 and unrestricted 151 | 32 → 32 | 165 → 167 | 54.68 → 55.38 |

Both modes take 75 accepted Newton iterations and no retries. The
maximum absolute differences are 8.55e-11 K in temperature and
5.83e-16 in H₂ fraction. At step 77 the LW difference is 9.18% of
the immediate peak. That field also varies with [time resolution](../cold77/README.md).
The total 2.2% reduction in elapsed time has no demonstrated benefit
on the expensive steps. Keep the extra branch out of the solver.

## Reproduce

Use the [integrated solver environment](../integrated/README.md) at
fe3be015bff6e7c7f45a4fc8ef4a31a29c8a448f. Extract the checked, cold77,
retry and later archives as in their reports. Use one thread.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
here="$d/delayed"
(cd "$here" && shasum -a 256 -c archive.sha256)
tar -xf "$here/delayed.tar.xz" -C "$root"
python3 -B test/check_lw_setup.py "$root/delayed/runs" | cmp - "$here/results.csv"
work=$(mktemp -d)
r="$root/checked/z101"
q="$root/later/source151"
julia --startup-file=no -t1 --compiled-modules=existing --project="$W" \
    test/probe_lw_setup.jl "$LIT" "$work/setup" "$r" 3 "$r" 14 "$r" 27 \
    "$root/cold77/control77" 77 "$root/retry/suite" 109 "$q" 151 "$q" free-151
python3 -B test/check_lw_setup.py "$work/setup"
```
