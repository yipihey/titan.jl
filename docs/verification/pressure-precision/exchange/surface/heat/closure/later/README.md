# A second adaptive interval ending near 24,176 K

[Run 92 samples](history.csv) · [First common step](first.csv) · [Last common time](end.csv) · [Trial summary](trial/result.csv) · [Decisions](trial/proposals.csv)

The [earlier comparison](../adaptive/README.md) ended at Run 92
step 245. Start this independent trial from that original checkpoint.
Allow the [same experimental correction](../README.md) with the
same time controller. Target only the original step 330 clock,
25,208.072 seconds after step 245. No state from the earlier
experiment enters either trajectory.

| Work | Run 92 | Trial |
| --- | ---: | ---: |
| Accepted steps | 85 | 14 |
| Rejections | 26 | 2 |
| Largest accepted duration (s) | 660 | 3340 |
| Gas solves in retained stages | 797 | 87 |
| Newton iterations in accepted attempts | 1179 | 185 |
| GMRES iterations including retries | 7349 | 1021 |
| H₂ transfers | 447 | 73 |
| Sum of absolute energy imbalances (erg) | 2.65e36 | 3.08e35 |

Both first steps last 659.669 s. The trial reduces GMRES from
129 to 30. The maximum temperature difference then is 5.09e-11 K
or less. From there, over 24,548.403 s, the warm steps take
2,292.14 solver seconds on the original schedule and 337.41 on
the trial schedule. This factor of 6.79 includes the effect of
changing timesteps. The trial costs 694.79 solver seconds including
compilation on the first step. The two runs took place at different
times on the same machine.

## Remaining limitations

The correction passes on 56 of 136 proposals. Trial steps 251 and
254 retry once each. The logs preserve the decisions without
isolating the cause of each rejection. In the original run,
2,955 linear iterations occur outside the retained stages.
At least 428 retained gas solves lack a subsequent transfer
request. The largest absolute group contribution at the peak
shell comes from group 2 on 45 steps and group 4 on 40. These
are integrated residuals on accepted steps.

At the final time, both solutions select surface face 15 and shock
candidate 16. The maximum temperature difference is 0.533 K in
shell 16. Maximum absolute xH₂ difference is 3.53e-5 in the same
shell. Maximum density difference relative to each original shell
is 1.73e-4. The largest LW energy and flux differences divided by
their respective original profile peaks are 1.13e-4 and 8.44e-5.
Integrated escaping H₂ energy agrees within 8e-10 relative. The
trial's maximum H₂ coupling defect is 4.99e-9 or less.

The 15 original shells above the shielding range at step 330
contain 5.75e-6 of the cloud H₂ inventory. The central xH₂ is
0.0482. The shielding extrapolation and spatial errors remain
unresolved. These results describe a numerical replay, separate
from the continuous run.

## Reproduction

Restore the [step 245 inputs](../../work/README.md). Use the pinned
solver and environment there. Keep the experimental Julia process
separate from the integrated solver.

```bash
t=docs/verification/pressure-precision/exchange/surface/heat/closure/later
(cd "$t" && shasum -a 256 -c archive.sha256)
(cd "$t/trial" && shasum -a 256 -c archive.sha256)
tar -xf "$t/ionizing.tar.xz" -C "$work"
tar -xf "$t/trial/ion-trial.tar.xz" -C "$work"
r="$work/ionizing"
cmp "$work/hotter/ck/ck_000000245.h5" "$r/ck/ck_000000245.h5"
python3 -B scripts/cloud_hot_core.py "$r" --work | cmp - "$t/history.csv"
julia --startup-file=no -t1 --compiled-modules=existing --project="$C" \
    test/trial_hot_closure.jl --adaptive "$LIT" "$r" "$work/new" 245 330
for o in "$work/ion-trial" "$work/new"; do
    python3 -B test/check_hot_closure.py "$r" "$o" 245 330 --adaptive | cmp - "$t/trial/result.csv"
    python3 -B test/check_hot_closure.py "$r" "$o" 245 330 --adaptive --proposals | cmp - "$t/trial/proposals.csv"
    python3 -B scripts/compare_cloud_states.py "$r/ck/ck_000000246.h5" "$o/bins-1/step-246.h5" | cmp - "$t/first.csv"
    python3 -B scripts/compare_cloud_states.py "$r/ck/ck_000000330.h5" "$o/bins-1/step-259.h5" | cmp - "$t/end.csv"
done
```

Regenerate the original data using `python3 -B scripts/cloud_slice.py "$R92" 245 330 "$work/new-slice" --parent "$P92"`.
