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

## Same endpoint and starting state

The new [control](control.csv) and [bounded trial](bounded.csv)
began with identical configuration, boundary and dependency files.
All [48 exported checkpoint fields](start.csv) in the comparison
match at initialization, including molecular populations. The
[28 shared clocks](shared.csv) are the first 27 states including
initialization, followed by the exact 15,000 yr endpoint. Each
calculation took 35 accepted steps. The control agrees with the
Run 54 comparison above field by field at step 26.

| Quantity | Control | Bounded |
|---|---:|---:|
| First sampled outward peak (m/s) | 6.413 | 6.413 |
| Central temperature range (K) | 14.751 | 14.680 |
| Peak sampled outward face speed (m/s) | 19.885 | 18.185 |
| Age at that peak (yr) | 14,190.7 | 14,100.3 |
| Outward peak at 15,000 yr (m/s) | 8.031 | 9.341 |
| Central temperature at 15,000 yr (K) | 256.186 | 256.573 |
| GMRES iterations including retries | 664 | 684 |
| H₂ transfers | 109 | 117 |
| Time error retries | 1 | 3 |
| Step wall time including compilation (s) | 977 | 1,017 |

The [control](control/solver.csv) and [trial](bounded/solver.csv)
first take different durations at step 27. At step 29 the times
differ by 1.03 days and the central temperatures by 3.45e−6 K.
The time error estimates are 0.4276607 and 0.4276613. Yet the
control uses 20 Newton iterations against 11 in the trial. The
[controller](../../../../../src/solver/Trbdf2.jl) uses the most
expensive stage and fallback history to limit growth. The control
increases its timestep by a factor 1.05 and the trial by 1.362.
The next samples are 393 yr apart.

At the [common endpoint](end.csv) the maximum local fractional
density difference is 0.222%, the maximum absolute temperature
difference is 0.387 K and the largest face speed difference is
1.31 m/s. Cumulative H₂ escape differs by 1.82e−9 relative.
The smaller sampled peak reverses order at the common endpoint.
These histories combine reconstruction and adaptive time sampling.
They give no clear evidence that bounding faces suppresses the
wave or reduces cost. Keep this change experimental. The
[separate spatial study](../../density/space/wave/README.md)
shows a larger sensitivity to grid spacing in the first pulse.

## Validation status

Trial d7d3fffa passed the 126 focused checks, the problem list,
smoke run, two-step Eulerian run and status check, workflow tests
and all 12,316 solver tests. Production passed 396 of 399.
The [same three derivative tests](../../../production-slopes/README.md)
failed at lines 442, 472 and 532. The restart tests passed.
No acceptance criteria were relaxed.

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
python3 -B scripts/cloud_prefix.py "$CONTROL" 35 "$d/control"
python3 -B scripts/red_reversal.py "$CONTROL" 35 --core | cmp - "$d/control.csv"
python3 -B scripts/red_reversal.py "$CONTROL" 35 --solver "$BOUNDED" 35 | cmp - "$d/shared.csv"
python3 -B "$d/../compare.py" "$d/control.csv" "$d/bounded.csv"
for spec in 0:start 26:run54-26 35:end
do
  file=$(printf 'ck/ck_%09d.h5' "${spec%:*}")
  python3 -B scripts/compare_cloud_states.py "$CONTROL/$file" "$BOUNDED/$file" | cmp - "$d/${spec#*:}.csv"
done
python3 -B scripts/compare_cloud_states.py "$RUN54/ck/ck_000000026.h5" \
  "$BOUNDED/ck/ck_000000026.h5" | cmp - "$d/run54-26.csv"
```
