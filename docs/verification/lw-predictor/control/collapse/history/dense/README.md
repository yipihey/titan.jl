# Does weak LW radiation slow the molecular collapse?

[Work](work.csv) · [Profiles](profiles.csv) · [Exposure differences](exposure.csv) · [Timestep terms](estimates.csv) · [Roundoff](roundoff.csv) · [Stopping tests](steps.csv) · [Replay data](cases.tar.xz)

Keep the coupled transport and existing tolerances. Across eight
Run 96 probes the lower LW weights saved **two of 1,146 GMRES
iterations**. Both settings required 177 Newton updates and 86
formal H₂ transfers. Single timing samples total 233.0 and 229.9 s
respectively, excluding warmups. With concurrent workers this
difference is too small to establish a speedup.

## Three additional probes

Pick step 381 for peak GMRES work among steps 376–470 with no
rejections, 437 for the first central temperature above 2,000 K
and 470 for the end of this [history](../README.md). Each replay
starts from the original preceding checkpoint with an empty cache.
All controls reproduced the saved states exactly. The same
[linear metric experiment](../../README.md) reduces all 101 LW
energy and 102 flux weights at every assembly by increasing the
denominator floor fraction from 10⁻¹⁰ to 0.05 in GMRES only.
The nonlinear, line closure and timestep checks remain unchanged.

| Step | GMRES control | GMRES reduced | Newton in both | Transfers in both | Control s | Reduced s |
|---:|---:|---:|---:|---:|---:|---:|
| 381 | 300 | 300 | 33 | 16 | 45.44 | 44.45 |
| 437 | 151 | 151 | 16 | 10 | 27.29 | 28.76 |
| 470 | 96 | 91 | 12 | 6 | 18.76 | 17.99 |

The [previous five probes](../linear/README.md) cost three extra
iterations. Here the largest absolute temperature difference is
5.92 × 10⁻¹¹ K or less and the largest H₂ fraction difference is
below 6.11 × 10⁻¹⁵. No trials had rejections.

## What sets the timestep?

Central density wins all three time estimates, with normalized terms
of 0.836, 0.840 and 0.827. Removing the LW term at fixed states
leaves each maximum unchanged. LW never led the 61 Newton updates
and never failed the ordinary residual cap alone after a small update.

The recorded peak LW term is zero at 437 and 470. When the group
energy is tiny compared with the 5% total energy offset, computing
three separate logarithms and then differencing can lose the change.
For the recorded shell use log1p[(E₂ − E₁)/(offset + E₁)] for each
log difference. The central terms are 1.35 × 10⁻¹⁹ and 2.67 × 10⁻¹⁸
respectively, confirmed with 64 decimal digits. At 381 the recorded
6.55 × 10⁻¹⁶ becomes 5.32 × 10⁻¹⁶. These values apply to the stored
shell only. Other shells tied at zero are absent from the trace.

A separate fixed-gas test replaces the LW field at the endpoint
with its previous value. For these three steps, multiplying the
maximum change in local forward dissociation rate per molecule
by Δt gives at most 1.65 × 10⁻²¹. The corresponding heating and
interior momentum changes per unit mass are at most 1.14 × 10⁻¹⁸ cₛ²
and 5.73 × 10⁻²³ cₛ. Neither accumulated transport error nor the
response of a [hot core](../../../README.md) follows from that test.

## Reproduce

Use the [same environment and solver](../../README.md).
The history check compares both input and output checkpoint
digests of each control with the continuous run.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/lw-predictor/control/collapse/history/dense
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
(cd "$p/.." && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/cases.tar.xz" -C "$w"
python3 -B test/check_lw_linear.py "$w/r96" "$w/trial" "$w/compare" --history "$p/../endpoints.jsonl.gz"
python3 -B test/check_lw_limits.py "$w" "$w/check" "$w/trace"
python3 -B test/check_lw_roundoff.py "$w/trace/errors.csv" "$w/check/roundoff.csv"
for f in steps estimates roundoff; do cmp "$w/check/$f.csv" "$p/$f.csv"; done
for f in work profiles exposure; do cmp "$w/compare/$f.csv" "$p/$f.csv"; done
```

For new Julia runs use the warmup order below. The solver ledger
stays in chronological order. Wall times and allocated bytes may vary.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
cmd=(julia --startup-file=no -t1 --compiled-modules=existing --project="$X")
root="$w/r96"
cases=("$root" r96 437 "$root" r96 381 "$root" r96 470)
"${cmd[@]}" test/lw_limits.jl "$LIT" "$w/observed" "${cases[@]}"
"${cmd[@]}" -O1 test/lw_hold.jl "$LIT" "$w/observed/hold.csv" "${cases[@]}"
diff -r "$w/trace" "$w/observed"
"${cmd[@]}" test/lw_linear.jl "$LIT" "$root" "$w/new" 437 381 470
python3 -B test/check_lw_linear.py "$root" "$w/new" "$w/result" --history "$p/../endpoints.jsonl.gz"
for f in profiles exposure; do cmp "$w/result/$f.csv" "$p/$f.csv"; done
```
