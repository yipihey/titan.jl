# Adaptive replay from Run 92 step 204

[Endpoint](result.csv) · [First clock in common](first.csv) · [Final profiles](end.csv) · [Correction decisions](proposals.csv) · [States and logs](adaptive.tar.xz)

The [matched-step test](../README.md) showed that the radiation
correction reduces iterations on the same schedule. Here the
controller can change the schedule. Both calculations start at
the identical step 204 checkpoint and end 31,016.264 s later.
The replay uses only the final output time as a target. All other
step limits and tolerances stay in effect. The last three steps
split the remaining duration to reach the exact two-part clock.
The split is a consequence of the comparison schedule.

| Work over the full interval | Run 92 | Correction |
| --- | ---: | ---: |
| Accepted steps | 41 | 9 |
| Stage retries | 13 | 0 |
| Newton iterations in accepted attempts | 632 | 104 |
| GMRES iterations including retries | 4231 | 413 |
| Gas solves in retained stages | 418 | 38 |
| H₂ transfers | 211 | 46 |
| Largest accepted step (s) | 1736 | 8574 |
| Sum of absolute energy imbalances (erg) | 1.15e36 | 2.45e35 |

The correction passed on 35 of 37 proposals. The other two remained
with the ordinary gas iteration. The largest accepted fractional
change to a radiation energy was 8.34e-7. The maximum H₂ coupling
defect was 2.76e-8. Escaping H₂ energy differed by 3.56e-10 relative.

The first corrected step ends at the original step 206 time. From
that point on, both runs are warm. Over the same remaining 29,252 s,
39 original steps took 1127.70 wall seconds versus 154.84 for eight
corrected steps, a factor of 7.28 in this sample. These are solver
timings at different times on the same machine. They exclude
checkpoint and export time. Including the first step with compilation,
the corrected advance took 494.11 solver seconds. The already warm
original interval took 1180.62 s. Neither figure includes startup
before the solver call.

## Endpoint comparison

| Maximum difference | First common time | Final time |
| --- | ---: | ---: |
| Temperature (K) | 0.0206 | 2.236 |
| Density, relative per shell | 1.08e-6 | 7.75e-4 |
| xH₂, absolute | 4.04e-7 | 1.95e-4 |
| LW energy / reference peak | 1.05e-5 | 2.40e-4 |
| LW flux / reference peak | 1.53e-6 | 7.29e-4 |

Both endpoints select surface face 15 and shock candidate 16. The
largest temperature difference occurs in shell 16, the largest
molecular fraction difference in shell 17. Central temperature
changes from 20,371.39 K to 20,370.73 K. The earlier comparison at
fixed timesteps had much smaller differences. This test changes
both iteration and time sampling. The original trajectory is also
a numerical approximation. Neither trajectory establishes the
accuracy of the shielding extrapolation or shock structure.
The [time refinement](refined/README.md) brings the maximum
temperature difference down to 0.029 K with 35 accepted steps.

## Reproduce

Restore the [longer Run 92 interval](../../work/README.md). For
a fresh replay, run the [adaptive command](../README.md) and
substitute its new directory for the extracted adaptive directory.

```bash
t=docs/verification/pressure-precision/exchange/surface/heat/closure/adaptive
(cd "$t" && shasum -a 256 -c archive.sha256)
tar -xf "$t/adaptive.tar.xz" -C "$work"
r="$work/hotter"
z="$work/adaptive"
python3 -B test/check_hot_closure.py "$r" "$z" 204 245 --adaptive | cmp - "$t/result.csv"
python3 -B test/check_hot_closure.py "$r" "$z" 204 245 --adaptive --proposals | cmp - "$t/proposals.csv"
python3 -B scripts/compare_cloud_states.py "$r/ck/ck_000000206.h5" "$z/bins-1/step-205.h5" | cmp - "$t/first.csv"
python3 -B scripts/compare_cloud_states.py "$r/ck/ck_000000245.h5" "$z/bins-1/step-213.h5" | cmp - "$t/end.csv"
```
