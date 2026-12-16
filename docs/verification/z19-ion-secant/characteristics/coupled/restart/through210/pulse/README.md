# Strong LW response with the native predictor

The [synthetic pulse](../../through180/pulse/README.md) adds the
same isotropic LW energy to the same step 170 material state in
all experiments. It is separate from Run 66. The reference solver
rejected two attempts before accepting one quarter of its proposed
step. In the matching trial the compact solver was capped at that duration,
152,588,604.716 s, with the original pulse amplitude.

Both [initial states](audit/pulse.csv) match exactly after decoding.
The first [quarter-duration joint correction](quarter/verification.csv) required two
Newton iterations. All eight joint solves passed the subsequent LW
check. The [accepted step](quarter/steps.csv) required 25 Newton
iterations and 79 GMRES iterations. It had no retries. The difference
in retry histories precludes a speed comparison.

At the [same clock](audit/matched.csv), the largest absolute changes
from the original solution were 1.55 × 10⁻¹² in hydrogen nuclei
fraction bound in H₂ and 1.57 × 10⁻⁶ K in temperature. The signed
relative change in integrated line escape was −3.06 × 10⁻¹⁰.
The [quarter-duration independent comparison](quarter.csv) covers all 100 shells.
The final controller proposals differ, so the two bundles cannot
be substituted for one another. A transient pulse cannot establish
accuracy for sustained stellar irradiation.

## Response over the original proposal

The [uncapped trial](full/steps.csv) advanced 610,354,418.863 s.
After three coupled Newton iterations, the first post-solve probe
still required a [1.76 × 10⁻⁶ fractional correction](full/check-1/block.csv)
against 10⁻⁶. The check permits no updates. Its reported budget
failure triggered a fresh LW solve and one more coupled iteration.
The [next probe](full/repeat-1-2/check-1/block.csv) required
5.25 × 10⁻¹². The trial finished without timestep rejection.
Its largest H₂ fraction difference from the [earlier accelerated
solution](full.csv) at the same clock was 2.67 × 10⁻¹⁵. This tests
two implementations of the accelerated method. Only the shorter
interval has a directly matching original-solver endpoint.

## Reproduction

Use the [earlier pulse setup](../../through180/pulse/README.md#reproduction)
and the [native project](../native/README.md) at `436ed0f4`.
The pulse driver adds a new trial contract without changing the
initial perturbation. Check the stored experiments as follows.

```bash
export PYTHONPATH=test:scripts
d="$r/through210/pulse"
old="$r/through180/pulse"
weak="$r/through180/preconditioner/trial"
prior="$r/through170"
python3 -B test/check_lw_native.py --pulse "$Y/config.toml" "$old/reference" \
    "$d/quarter" "$OUT/quarter.csv"
cmp "$d/quarter.csv" "$OUT/quarter.csv"
python3 -B test/check_lw_native.py --pulse "$Y/config.toml" "$old/angular" \
    "$d/full" "$OUT/full.csv"
cmp "$d/full.csv" "$OUT/full.csv"
"${j[@]}" test/check_lw_pulse.jl "${inputs[@]}" "$prior" "$OUT/audit" \
    "$old/reference" "$old/angular" "$weak" "$old/quarter" "$LW" "$d/quarter" "$d/full"
diff -r "$d/audit" "$OUT/audit"
```

To integrate the synthetic pulse in a separate process, use one
BLAS thread and a fresh directory.

```bash
julia --project="$LW" --startup-file=no --compiled-modules=existing -t1 -O2 \
    -L scripts/lw_pulse.jl scripts/cloud_lw_native.jl --parts=4 \
    "${inputs[@]}" "$prior" "$OUT/quarter" 171
cmp "$d/quarter/steps.csv" "$OUT/quarter/steps.csv"
julia --project="$LW" --startup-file=no --compiled-modules=existing -t1 -O2 \
    -L scripts/lw_pulse.jl scripts/cloud_lw_native.jl --parts=1 \
    "${inputs[@]}" "$prior" "$OUT/full" 171
cmp "$d/full/steps.csv" "$OUT/full/steps.csv"
```
