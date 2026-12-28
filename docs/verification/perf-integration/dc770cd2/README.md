# Run 110 upstream audit through 7a3b90d2

The early interval got faster. A late restart still takes a much smaller
step than the original solver. Keep the continuous calculation on its
archived solver while investigating that change.

## Equal physical time

Run 110 has 209 shells here. Starting at step 954 the full interval
advances 2462.864 s, or 6.844e-11 of the initial free-fall time
(35983529874075.22 s). The [warm totals](summary.csv) exclude the
first advance and the exact restart check. All cases then advance the
same 2292.407 s. Allocation counts below are cumulative decimal GB.

| Case | Revision | Workers | Warm seconds | GB allocated | Newton | GMRES |
|---|---|---:|---:|---:|---:|---:|
| base | e888c654 | 1 | 545.46 | 17.42 | 99 | 472 |
| merged | dc770cd2 | 1 | 509.95 | 18.23 | 99 | 472 |
| latest | f7b65f93 | 1 | 496.56 | 18.28 | 99 | 472 |
| opt | f7b65f93 with reuse | 1 | 1654.69 | 109.33 | 419 | 4015 |
| tip | ef3bd799 | 1 | 464.51 | 17.25 | 99 | 467 |
| tipopt | ef3bd799 with reuse | 1 | 1064.99 | 55.41 | 419 | 2344 |
| one | e916c61c | 1 | 452.44 | 17.24 | 99 | 467 |
| two | e916c61c | 2 | 255.17 | 17.78 | 99 | 477 |
| lw | 7a3b90d2 | 1 | 454.02 | 17.24 | 99 | 467 |

Single-worker warm time fell 16.8% from base to lw. The e916c61c
two-worker trial was 1.77 times as fast as one worker. These are
individual laptop measurements. Single-worker trials could share
the machine with Run 110. The two-worker trial ran separately.
The default cases all used nine warm steps and 36 H₂ transfers.
[Final differences from base](lw/endpoint.csv) include at most
9.46e-11 K in temperature and 1.14e-14 in absolute H₂ populations.
[Two versus one](two/endpoint.csv) differs by at most 1.10e-10 K.
Both preconditioner reuse trials incurred a rejection and needed
12 warm steps and 62 transfers. Leave reuse off for this case.

## Compilation and tests

[Separate processes](process.csv) show where the costs went.
With five packages rebuilt and 76 cached, loading Titan fell from
2406 to 238 seconds and peak resident memory from 48.45 to 7.83 GB
(base to one). The smaller solver precompile workload moves work to
first use. First advance compile time rose from 6.7 to 194.3 seconds.
The subsequent replay process including I/O and restart grew from
713 to 919 seconds and 3.63 to 15.25 GB peak resident memory.
The two-worker replay took 625 seconds. Repeated short Julia jobs
can therefore cost more even when steady evolution is faster.

The fast suite passed 10938 checks plus 87 gates in 684 s on merged,
10962 plus 87 in 689 s on one and 10962 plus 87 in 658 s on lw.
Base failed six atomic reference checks. Substituting only the updated
fixture passed 828 atomic checks but exposed 12 failed Ensman solves.
There is no matched passing baseline for a test speedup claim.
The H₂ reuse test passed 72 checks on one, two and lw. The full
extended suite was not run.

The [100-zone Ensman trace](shock.csv) uses the underflow guard test
in test/test_section3_hygiene.jl on dc770cd2. Record the maximum
temperature and group 2 energy after each advance for each guard.
At guard 1e-240, step 2 reached 505 K while peak optical energy was
still 5.25e-237 erg/cm³. Step 3 reached 702 K and 5.12e-7 erg/cm³.
Guard invariance alone cannot establish the accuracy of activation.
An experimental reseed changed the timestep history and was excluded.
Compare the onset at fixed physical times under refinement before
relying on this behavior. The later LW exception targets another group.

## Late restart at step 4463

The [archived f441d875 solver](late/archive.csv) took the full
24955.88 s TR-BDF2 step with 9 Newton and 71 GMRES iterations.
Base, latest, one and lw all accepted only 1559.74 s via backward
Euler. This difference predates dc770cd2. The [40](late/first-40-stages.csv)
and [80](late/first-80-stages.csv) GMRES limits on lw gave the same
544 total iterations. Four rejected attempts halved the step four
times. The fifth TR stage also failed, followed by a successful Euler
solve at the same size. The reported zero error for fallback cannot
establish TR-BDF2 accuracy. These data isolate a restart discrepancy,
without identifying the responsible equation or revision.
See the [shell 117 analysis](../../graded-transfer/options/cloud209/branch/front/chemistry-clock/shell117/README.md)
for the separate accuracy limit on the successful archived trajectory.

## Reproduction

Use Julia 1.12.6 with the resolved project environment in each revision.
Set AUDIT to this directory, FRONT to the linked shell 117 directory,
B to Run 110, LIT to verified tables, and OUT to a fresh path.
Use one Julia worker except for two. The drivers check checkpoint hashes.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
/usr/bin/time -l julia --startup-file=no --project=. -e 'using Titan'
/usr/bin/time -l julia --startup-file=no --project=. --compiled-modules=existing \
  "$AUDIT/../v4/interval.jl" "$LIT" "$B" "$OUT"
julia --startup-file=no --project=. --compiled-modules=existing test/runtests.jl --fast
julia --startup-file=no --project=. --compiled-modules=existing test/test_h2_reuse.jl "$LIT"
julia --startup-file=no --project=. --compiled-modules=existing \
  "$FRONT/first.jl" "$LIT" "$B" "$OUT/first"
```

Append reuse to interval.jl arguments for opt and tipopt. Append 40
or 80 to first.jl arguments on lw with separate output prefixes for
the stage traces. Compare final checkpoints with the integration
script scripts/compare_cloud_states.py using step 964 for defaults,
967 for reuse and --h2-precond-reuse for the latter comparisons.
Run summarize.py with case directories in table order to regenerate
summary.csv.

## Which equation remains large?

A separate 7a3b90d2 replay recorded the [weighted residual maximum](late/residuals.csv)
at the start of each linear solve. The aggregate result matched first-40.csv
exactly, as did every stage field except wall time. Each TR interval has
length (2 − √2) times the proposed full step. Rebuilt linearizations
can repeat an iteration number. Outer refreshes restart the counter.

| Full step (s) | Last recorded TR peak | Shell | Equation |
|---:|---:|---:|---|
| 24955.88 | 3.43e-5 | 117 | D⁺ |
| 12477.94 | 4.09e-5 | 117 | H-ionizing energy |
| 6238.97 | 4.71e-5 | 117 | H-ionizing energy |
| 3119.49 | 2.98e-5 | 117 | H-ionizing energy |
| 1559.74 | 2.59e-9 | 117 | H-ionizing energy |

With six groups, row 22 is species 5 and row 12 is group 4 energy
(13.58994–24.58739 eV). The latter is distinct from LW in group 3.
Both rows peak in the shell where H₂ is dissociating. The table
identifies the largest scaled equation before the final update.
It cannot establish the cause of stagnation or explain why the fifth
TR attempt failed despite a small residual. Check the update and outer
convergence criteria before considering changes to numerical tolerances.

To reproduce, apply the [diagnostic patch](late/trace.patch) in an
isolated clean 7a3b90d2 checkout and rerun the late test. Use a new
output prefix and allow Julia to rebuild the modified solver.

```sh
git apply --unidiff-zero "$AUDIT/late/trace.patch"
julia --project=. --startup-file=no "$FRONT/first.jl" "$LIT" "$B" "$OUT/trace" 40 > "$OUT/trace.log"
grep '^PEAK,' "$OUT/trace.log" | cut -d, -f2- | diff - <(tail -n +2 "$AUDIT/late/residuals.csv")
```

[The follow-up replay](late/coupling/README.md) identifies the failed gas check and separates changes to mixing, interface opacity and momentum reconstruction.
