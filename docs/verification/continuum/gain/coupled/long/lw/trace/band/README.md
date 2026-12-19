# Inward radiation preconditioner trial at step 215

Use the [replay instructions](../README.md) with 8a6e399, step 215
and `--compare`. This experiment removes the replacement left-cell
derivative from the preconditioner. The physical equations stay fixed.
The [end times](compare.csv) agree exactly. Compare the [fields](215-fields.csv)
using the analysis at 398082f.

```sh
python3 -B scripts/compare_cloud_states.py "$RUN/ck/ck_000000215.h5" \
  "$OUT/trial-215.h5" > 215-fields.csv
```

The [trial](summary.csv) used 72 GMRES iterations and 10 Newton iterations
against 54 and 8 for the [original](../summary.csv). Disregard elapsed
time because both first calls include compilation and scheduling pauses.
The largest fractional differences in temperature and density were
4.495e−9 and 1.436e−10 respectively. The group 3 energy density in
shell 26 changed from 1.9854e−26 to 1.6613e−22 erg cm⁻³. The absolute
change there was 3.322 times the original group peak. Normalizing
the whole radiation tensor together gives only 5.707e−12 because
the largest energy density is in group 1. Check each band separately.

Neither solution has been shown correct for the weak UV field. This
trial cannot establish a speedup or justify a production change.
