# How much of the jump at step 1429 is accretion?

The surface finder moved outward from 3.13989 to 4.06561 R☉ in one
accepted step of the [101-shell collapse](../README.md). This added
one shell to the reported mass. The increase of 0.000715263 M☉
includes gas already in that shell.

| Sphere held fixed for the step | Net accumulation (M☉) | Contribution from switching faces (M☉) | Share from switch |
| --- | ---: | ---: | ---: |
| New, larger radius | 0.0000153902 | 0.000699873 | 97.85% |
| Old, smaller radius | 0.0000128860 | 0.000702377 | 98.20% |

The first row counts the shell at the beginning of the step, the
second at the end. Their difference measures the change in that
shell's mass. A radius is fixed only within a step. This diagnostic
cannot determine the shock trajectory inside a shell.

The explorer uses the larger radius. On a switch, the adjacent shock
scalar in the snapshot with the smaller surface must match that
radius exactly. This gives both masses at full precision without
reading rounded log profiles. A retreat can subtract mass while gas
still flows inward. The display omits percentages when the signs
oppose. To inspect this example open Run 100 with
`?run=run100&view=accretion-step&step=1429`.

From surface detection at step 576 through step 1437 the selected mass
grew by 0.01625046 M☉ in 3,243,905.51 s. Accumulation accounts for
0.01558629 M☉ and the signed switches for 0.00066417 M☉. Six inward
and eight outward switches partly cancel.

The [deuterium inventory](deuterium/README.md) applies the same
comparison to the fuel inside the detected surface.

## Reproduce the comparison

The [compressed measurements](surface.tar.xz) include the interval
table, 30 checkpoint profiles sampled at faces 13–22 and input hashes.
Profile face numbers count shells interior to a face. The solver's
one-based `j_surface` also counts the origin. To compare the old and
new radii use faces 20 and 21 on steps 1428 and 1429.

The browser check needs Playwright and the explorer serving Run 100
through at least step 1437. Regenerating the tables also requires the
original run from solver `d8a19c71`, Python 3.11+ and h5dump. The two
CSV digests cover each header and records through step 1437 only.
Run the following from the verification checkout with a new scratch
directory `$OUT`, the original run directory `$RUN` and its explorer
URL `$URL` including `?run=run100`.

```sh
mkdir "$OUT"
tar -xJf docs/verification/accretion-cost/surface/surface.tar.xz -C "$OUT"
node test/explorer_surface_steps.cjs "$URL" "$OUT/surface.csv"
PYTHONPATH=test:scripts python3 -B test/check_surface_history.py --run100 "$RUN" "$OUT/check"
for f in inputs.sha256 profiles.csv surface.csv; do cmp "$OUT/$f" "$OUT/check/$f" || exit 1; done
```

The reference uses the saved grid masses on both sides of every
switch and checks the scalar export against the diagnostic ledger.
The browser reproduced all 861 signed flow and selection pairs. The
older Run 96 regression covers another 423 intervals including four
retreats.
