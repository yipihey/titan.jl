# Does bounding face extrapolation reduce the startup wave?

The [bounded history](bounded.csv) reached 15,000 years in 35 steps
from the red dotted profile. It used 200 shells, 20,000 M☉ and the
[face rule](../README.md#face-reconstruction-trial) from d7d3fffa.
The initial gas falls inward at every noncentral face. The first
sample with outward motion occurs at 4,800.8 years on face 123.
The maximum sampled outward speed is 18.185 m/s at 14,100.3 years
on face 118. The central temperature ranges from 252.020 to
266.700 K. At the end it is 256.573 K. The absolute difference
between the two innermost shell temperatures stays below 2e−10 K.

[Run 54](../../../continuum/angular/transient.md) samples the same
clock through step 26. The [step 26 differences](run54-26.csv)
are at most 8.75e−5 K in temperature and 6.28e−5 m/s in face
speed. Run 54 then shortens its next step to land on an earlier
target. It also predates the fixed-origin update. The 21.25 m/s
peak across 54–55 cannot isolate the effect of the reconstruction.
Use a separate control with identical inputs and target for that.

The [solver history](bounded/solver.csv) records 684 GMRES iterations,
117 transfers, three time error retries and no Newton retries.
Summing the per-step times gives 1,017 s including compilation.
The [energy history](bounded/conservation.csv) gives 1.22435e45 erg
in escaped H₂ energy and −1.980e39 erg in cumulative imbalance.
The latter is −1.62e−6 of the former. The imbalance covers the
whole energy ledger.

## Reproduce

Use Julia 1.12.6 with `--compiled-modules=existing -O2 -t1`, the
same manifest and [H₂ inputs](../../../h2/tables.toml) for both.
The trial uses d7d3fffa and the control uses 8cbc69f3, with
unchanged solver and driver from the common parent 81215bb9.
Run from each checkout with a fresh output directory.

```sh
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
bin/titan run eulerian --red-density --cloud-msun 20000 --nz 200 \
  --rtol 0.005 --compatible-gravity-work --h2-tables "$TABLES" \
  --cia --transient-ir --every 1 --snap 1 --steps 160 --wall 4800 \
  --until 4.73364e11 --out "$OUT"
bin/titan status "$OUT"
```

From the analysis checkout, use the preserved original run for
file hashes and timings. A repeat run has its own provenance.

```sh
d=docs/verification/red/startup/paired
python3 -B scripts/cloud_prefix.py "$BOUNDED" 35 "$d/bounded"
python3 -B scripts/red_reversal.py "$BOUNDED" 35 --core | cmp - "$d/bounded.csv"
python3 -B "$d/../compare.py" "$d/bounded.csv"
python3 -B scripts/compare_cloud_states.py "$RUN54/ck/ck_000000026.h5" \
  "$BOUNDED/ck/ck_000000026.h5" | cmp - "$d/run54-26.csv"
```
