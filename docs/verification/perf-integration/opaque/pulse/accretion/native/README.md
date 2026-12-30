# Isolating the local H₂ approximation

The [long experiment](../README.md) changed both the ray implementation
and the opaque-core treatment. Here both branches use the same archived
ray arithmetic and solver, with the opaque-core option as the only
configuration difference. Both start from the unchanged Run 110 checkpoint
5703, advance 161000 s (4.47e−9 of the initial central free-fall time),
and land on the same two-part clock at step 5711. The shortened final
step differs from the production step. These are isolated replays.

The [measured work](work.csv) shows a 1.74× throughput increase, from
1384.67 to 794.56 solver seconds. Each replay took 8 accepted steps,
7 error retries, 74 accepted Newton iterations and 67 H₂ transfers.
GMRES work increased from 1173 to 1180 iterations. Both runs include
compilation inside the step calls, exclude external I/O and used one
Julia thread each, sequentially alongside Run 110. These timings cover
a short retry-heavy interval on one host.

The full control matched the original state, controller and metadata
through step 5710 under h5diff. The [equal-time endpoint](endpoint.csv)
has maximum local fractional changes of 1.25e−13 in temperature and
2.94e−15 in density. The maximum absolute H₂ population change divided
by the largest reference population is 4.72e−14 or less. Low-part arrays
are rounding remainders whose separate relative changes are not physical
errors. The comparison combines them with their leading values. H₂
stage relative residuals stayed below 2.70e−9. This does not establish
accuracy at later stages or during a change in the screened region.

## Reproduction

Use the science-cloud209-screen branch at 06915c05 (9dabf9be adds
tests only), Julia 1.12.6, the Run 110 tables, and a package cache
built for this checkout. Set JULIA_NUM_THREADS, OPENBLAS_NUM_THREADS
and VECLIB_MAXIMUM_THREADS to 1. PARENT is the preserved step 5703
run directory with its original latest.toml, provenance, status,
boundary, configuration and checkpoint. The checker pins its SHA-256
against the original Run 110 directory B. OUT is a fresh directory.

    for mode in archive_full archive_screened; do
        extra=
        if [ "$mode" = archive_screened ]; then extra=--h2-opaque-core; fi
        bin/titan branch "$PARENT" --out "$OUT/$mode" --existing-cache --h2-tables "$LIT" --every 1 --snap 1 --steps 20 --until 136594583828000 --wall 3600 $extra || exit 1
    done

From the analysis checkout with h5diff and h5dump on PATH, regenerate
both tables in OUT.

    PYTHONPATH=scripts python3 -B docs/verification/perf-integration/opaque/pulse/accretion/native/check.py "$B" "$OUT" "$OUT"

## Restart

After saving the screened data, copy the entire inactive archive_screened
directory to restart under OUT. Run the following commands in the backport
checkout, leaving the original directory unchanged.

    bin/titan resume "$OUT/restart" --existing-cache --h2-tables "$LIT" --every 1 --snap 1 --steps 1 --until 136594583850000 --wall 1800
    bin/titan branch "$OUT/archive_screened" --out "$OUT/fork" --existing-cache --h2-tables "$LIT" --every 1 --snap 1 --steps 1 --until 136594583850000 --wall 1800
    for g in state controller meta; do
        h5diff "$OUT/restart/ck/ck_000005712.h5" "$OUT/fork/ck/ck_000005712.h5" "/$g" || exit 1
    done

Both paths retained screening, accepted 9989.739282040553 s, and matched
exactly under these checks. This tests two startup paths from disk.
An uninterrupted step across 5711 would also test in-memory history.

## Time refinement in a heating shell

Seven rejected attempts and the eight accepted steps at the production
tolerance had their peak curvature in the temperature of shell 124.
All [refinement paths](refine.csv) used the same initial state, proposal,
screening and final clock. The finest trial gives 5047.276 K and H₂
fraction 0.000148326 there. Differences below are relative to that
numerical reference, which has its own discretization error. F₂ is
optical flux at outer face 125. Timings include startup inside the
solver and exclude checkpoint I/O.

| Tolerance | Steps | Error retries | Solver s | ΔT | ΔH₂ | ΔF₂ |
|---|---:|---:|---:|---:|---:|---:|
| 0.00001953125 | 31 | 1 | 1318 | — | — | — |
| 0.000078125 | 12 | 1 | 611 | +0.014% | −0.146% | −0.043% |
| 0.0003125 | 8 | 7 | 795 | +0.033% | −0.335% | −0.100% |
| 0.00125 | 5 | 1 | 370 | +0.144% | −1.435% | −0.437% |
| 0.005 | 3 | 1 | 310 | +0.365% | −3.596% | −1.132% |
| 0.02 | 2 | 0 | 198 | +2.233% | −19.740% | −7.247% |
| 0.0003125 with growth hold | 8 | 3 | 581 | +0.049% | −0.497% | −0.151% |

The H₂ error at 0.02 is small relative to the global maximum but large
relative to the remaining molecules in this cell. The comparison is on
the 209-zone grid and cannot measure the error of the separate nz100 run.
The tighter 12-step calculation needed only 53 transfers versus 67 on
the 8-step baseline. The nonmonotone cost comes from retries. No trial
had a Newton rejection.

The hold trial at 2924a3c5 applies the existing growth restriction from
5f5e48ea for one proposal following an error retry. It leaves the
acceptance test intact. It cuts transfers to 47, with some loss of
accuracy. Keep the production control unchanged pending longer tests.

For each of the five alternative tolerances repeat the screened branch
command above with --rtol "$tol" --steps 60 --wall 4500 in place of the
step and wall budgets and use "$OUT/tol-$tol" as output, with decimal
labels as in the table. For hold, use 2924a3c5 and the screened branch
command with output "$OUT/hold" and the original tolerance. Regenerate
the table in the analysis checkout with

    PYTHONPATH=scripts python3 -B docs/verification/perf-integration/opaque/pulse/accretion/native/refine.py "$OUT" "$OUT/refine.csv" --hold

[The next comparison](continuation/README.md) isolates screening and step growth over a full shock crossing.

[The H211b filter experiment](filter/README.md) compares upstream step growth with the same screened controls.
