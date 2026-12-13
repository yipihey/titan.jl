# Fresh collapse with donor pressure

Solver 2596df8 passed the smoke, driver, workflow, integration,
solver and production checks. These include 12,309 solver checks
and 341 production checks. Validation used Julia 1.12.6 with -O0
and one thread including BLAS. The new cloud uses -O2.

The initial checkpoint state matches 341bbab exactly. The two
calculations also share the manifest, configuration and boundary.
We compared the entire [state](fields.csv), [forces](forces.csv)
and [H₂ profiles](lines.csv) at 514985351.5625 s. Through step 12,
the peak absolute temperature change at this endpoint is 3.33e−10 K
and the maximum fractional density difference is 2.11e−12.
These first steps are a control on early behaviour. They do not
reach the earlier radiation failure. The [checkpoint hashes](prefix.sha256)
refer to a new trajectory with its own inputs and solver provenance.

## Reproduce

Use WORK for the 2596df8 checkout, TRIAL for the 341bbab control,
TABLES for the recorded line sources, and new absolute paths for RUN
and OUT. ORIGINAL is the archived 2596df8 run. The prefix check accepts a longer managed run. Run from
the analysis checkout with the single-thread settings above.

```sh
set -e
mkdir "$OUT"
python3 -B scripts/cloud_prefix.py --at-least "$ORIGINAL" 12 "$HERE"
(cd "$WORK" && bin/titan run z19 --nz 100 --rtol 0.005 --compatible-gravity-work \
  --h2-tables "$TABLES" --every 1 --snap 1 --steps 512 --until 136853835481474.06 \
  --wall 14400 --out "$RUN")
for f in Manifest.toml config.toml boundary.toml
do
  cmp "$TRIAL/$f" "$RUN/$f"
done
h5diff -q "$TRIAL/ck/ck_000000000.h5" "$RUN/ck/ck_000000000.h5" /state
python3 -B scripts/compare_cloud_states.py "$TRIAL/ck/ck_000000012.h5" \
  "$RUN/ck/ck_000000012.h5" > "$OUT/fields.csv"
python3 -B scripts/compare_cloud_forces.py "$TRIAL" 12 "$RUN" 12 > "$OUT/forces.csv"
python3 -B scripts/compare_line_profiles.py "$TRIAL" 12 "$RUN" 12 > "$OUT/lines.csv"
```

Use the prefix check on ORIGINAL. Reproduction in a new
directory changes timing fields and provenance. Compare physical
fields separately. The scheduled continuation after reaching the
common time uses the same project and line tables, 128 additional
steps, a 10800 s wall budget and a checkpoint and profile every step.
