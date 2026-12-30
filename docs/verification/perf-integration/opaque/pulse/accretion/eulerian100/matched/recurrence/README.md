# Another IR retry sequence on the same 209-zone mesh

The [preceding interval](../README.md) ended just after the second
step collapse. We continued the full-assignment solver at 513e1db7
on a copy of its verified step 7253 archive and compared with the
original screened solver at 9dabf9be. These two histories share an
ancestor at 7200 and already differ at this interval's start.

| [Budget](budget.csv) | Original screened | Full assignment |
|---|---:|---:|
| Start and end steps | 7248–7274 | 7253–7255 |
| Elapsed seconds | 2396.796 | 2397.281 |
| Accepted steps | 26 | 2 |
| Accuracy retries | 5 | 0 |
| Newton retries | 0 | 0 |
| H₂ transfers | 98 | 7 |
| Sum of absolute energy defects / sum of absolute flux work | 1.57e−4 | 1.28e−5 |

The lower defect ratio in this window partly reflects fewer steps.
Across both windows combined, the sums of absolute energy defects
are 2.13e36 and 1.65e36 erg respectively. These totals do not measure
the local accuracy of radiation or gravity work.

The original [error checks](base_errors.csv) peak in IR energy at
shell 133 at step 7269, with score 1.096 and dt 251.04 s. At 7270
the controller rejects five proposals before accepting 4.264 s at
shell 131. The [full-assignment checks](full_errors.csv) accept
2039.86 s and then the target-limited 357.42 s. Two endpoint samples
cannot establish that a shorter transient was resolved. Compare step
and transfer counts only. The screened process paused at several steps
to yield its core and the second run paid startup compilation.

[Profiles](profiles.csv) use seconds relative to the trial start. The
original starts 0.492 s later and ends 0.00646 s later. Its final gas
temperature in shell 133 is 4.938 K versus 4.968 K in the trial.
IR luminosity entering 131 is 384.75 versus 383.56 solar luminosities.
The surface masses differ by 3.6e−10 solar masses. Cold gas continues
to lose heat despite the improved timesteps. This remains an unresolved
scientific issue.

## Reproduction

Use the [parent settings](../README.md). Copy RUN at step 7253 to a
new directory NEXT, preserving the original. S is the screened archive.
Run the solver from the 513e1db7 checkout and the analysis from the
verification checkout. OUT must be a new path.

    cp -R "$RUN" "$NEXT"
    julia --startup-file=no --gcthreads=1 --project=. --compiled-modules=existing scripts/experiment.jl resume "$NEXT" - 30 -1 default 0.03 140 3600 1 1 136594683333728.28 "$LIT" "" false
    PYTHONPATH=scripts python3 -B "$D/match_interval.py" --recurrence "$S" "$NEXT" "$OUT"

The final checkpoint SHA-256 is
de954e402468c3908dbfdbc8f87cad41a6f901656f812ac5973c3c92dbd21eb6.
