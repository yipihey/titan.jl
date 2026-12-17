# Weak molecular destruction and strong heating in Run 96

Keep the coupled LW solve. In five exact step replays its direct time
error never exceeded 2.01 × 10⁻⁷ on a scale of order one. The hot core
nonetheless responds strongly to errors in absorption in this band.
Reducing its influence on the linear solve has little effect on cost.

## Which equations control time?

| Step | Central T (K) | Largest term | Shell | Normalized error | LW term | GMRES |
|---:|---:|---|---:|---:|---:|---:|
| 493 | 2,570 | density | 18 | 0.836 | 0 recorded | 185 |
| 560 | 4,936 | density | 9 | 0.821 | 1.58 × 10⁻¹² | 52 |
| 584 | 8,602 | temperature | 7 | 0.803 | 2.04 × 10⁻⁸ | 48 |
| 588 | 10,115 | H₂ fraction | 7 | 1.088 | 1.21 × 10⁻⁷ | 50 |
| 597 | 13,070 | H₂ fraction | 14 | 0.775 | 2.00 × 10⁻⁷ | 47 |

[First three estimates](estimates.csv) · [Hot estimates](hot-estimates.csv) ·
[Roundoff](roundoff.csv) · [Hot roundoff](hot-roundoff.csv)

The controller uses a maximum over components with a 1.2 acceptance
limit on this solver. Removing LW at fixed stages changes none of these
maxima. At step 493 the recorded shell has a term of 6.69 × 10⁻²²
when evaluated with log1p. Other shells tied at zero were not recorded.
Across 68 Newton updates LW was largest four times, all at step 560.
It never failed the update test by itself or the residual test alone
after a small correction. An H₂ abundance error can limit the step
even when forward photodissociation is negligible.

## Which approximation is safe?

The [linear experiment](../../README.md) changes only the weighting
of the LW energies and fluxes inside GMRES. All final convergence tests,
preconditioning, transfer and time integration remain in force. The
three controls reproduce the saved states exactly. Step 493 incurred
the most linear work between steps 471 and 584. Steps 560 and 584
sample the rise in core radiation before a shell exceeds 10,000 K.

| Step | Control GMRES | Lower LW weight | Control seconds | Lower weight seconds |
|---:|---:|---:|---:|---:|
| 493 | 185 | 175 | 23.76 | 23.08 |
| 560 | 52 | 50 | 18.52 | 18.69 |
| 584 | 48 | 50 | 18.48 | 18.88 |

Combining these with the [first eight probes](../dense/README.md)
gives 1,431 versus 1,419 linear iterations, 216 Newton updates and
104 formal transfers in both. These single timings omit warmup.
Concurrent work and compilation make a 0.11 s difference in 60.76 s
inconclusive. Across the three new pairs, absolute discrepancies were
below 3.67 × 10⁻¹¹ K and 6.00 × 10⁻¹⁵ in H₂ fraction. The two hottest
steps have controller and source tests only.

[Work](work.csv) · [Profile differences](profiles.csv) ·
[Photodissociation differences](exposure.csv)

## Why a chemical threshold alone is unsafe

Through step 584, summing the maximum shielded forward exposure over
shells at both ends of each step gives 2.45 × 10⁻⁸ per molecule under
linear interpolation of rates. This uses Titan's inclusive outward
column. It cannot resolve a flash between endpoints or establish the
accuracy of that shielding prescription for light from an internal source.
At step 584 the peak unshielded exposure is 2.73 × 10⁵ and the shielded
value is 1.11 × 10⁻¹¹. At 588 and 597 respectively, 10 and 15 shells
exceed the shielding diagnostic's 10,000 K range. At 597 the in-range
peak is 1.53 × 10⁻¹¹ versus 1.62 × 10⁻⁹ with extrapolation.

[History extension](history.csv) · [Shielding](steps.csv) ·
[Hot shielding](hot-steps.csv)

Hold the endpoint gas fixed and multiply group 3 energy and flux by
1 + 10⁻⁶. Recompute all sources and sum absolute changes in specific
net heating across groups, times Δt divided by cₛ² = (5/3) P/ρ.
Take the maximum over shells. This is a stiffness diagnostic. A coupled
step allows gas and radiation to relax, so this does not predict its
temperature error. At 584 the normalized response is 9.71 × 10⁻⁷.
At 597 it reaches 0.00760 despite a change of just 1.62 × 10⁻¹⁵ in
forward exposure per molecule at the most affected shell. Almost all of the heating response
comes from absorption in group 3. If the previous field is held at
584, the signed heating change in shell 1 is −0.439 cₛ² per unit mass.

[Signed components](heating.csv) · [Hot components](hot-heating.csv)

For a future accelerator, start with a cheaper predictor and retain the
ordinary coupled acceptance tests. For a trial of duration τ, compare
τ x(H₂) |δk|, τ |δq| and τ |δa| to the remaining local budgets for
abundance, specific energy and velocity. Include newly formed molecules,
reverse rates, all absorbing species and radiation transport. Use the
full correction whenever any bound is unavailable or exceeded. Differences
between guesses alone cannot certify the error. The existing weights
already keep weak LW curvature small, and these experiments give no
reason to add a production threshold or a temperature switch.

## Reproduce

Use the [same solver and inputs](../../README.md) as the earlier
experiments. The archive contains six checkpoints for the first three
trials, four for the hotter checks, their solver rows, traces and the
linear comparisons. Reconstruct the full history using the original
prefix to avoid duplicating it.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/lw-predictor/control/collapse/history
d="$p/hot"
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
(cd "$d" && shasum -a 256 -c inputs.sha256)
tar -xJf "$d/cases.tar.xz" -C "$w"
python3 -B - "$p" "$w/history.gz" <<'PY'
import gzip,json,sys
from pathlib import Path
p=Path(sys.argv[1])
with gzip.open(p/"endpoints.jsonl.gz","rb") as a, gzip.open(p/"hot/steps471-584.jsonl.gz","rb") as b, gzip.open(sys.argv[2],"wb") as out:
    header=json.loads(next(a))
    assert header["end"]==470
    header["end"]=584
    out.write(json.dumps(header).encode()+b"\n")
    out.writelines(a)
    out.writelines(b)
PY
python3 -B test/check_lw_history.py "$w/history.gz" "$w/history.csv"
head -471 "$w/history.csv" | cmp - "$p/exposure.csv"
sed -n '1p;472,$p' "$w/history.csv" | cmp - "$d/history.csv"
for suffix in "" hot; do
    r="$w/$suffix"
    python3 -B test/check_lw_limits.py "$r" "$r/check" "$r/observe"
    python3 -B test/check_lw_roundoff.py "$r/observe/errors.csv" "$r/check/roundoff.csv"
    python3 -B test/check_lw_components.py "$r/r96" "$r/observe" "$r/check/heating.csv"
    for f in steps estimates roundoff heating; do cmp "$r/check/$f.csv" "$d/${suffix:+hot-}$f.csv"; done
done
python3 -B test/check_lw_linear.py "$w/r96" "$w/trial" "$w/check_linear" --history "$w/history.gz"
for f in work profiles exposure; do cmp "$w/check_linear/$f.csv" "$d/$f.csv"; done
```

For new Julia replays, set X to a clean checkout of `6607545c`
with the pinned environment and LIT to the verified data root. Run
from the verification checkout after extraction above.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
cmd=(julia --startup-file=no -t1 --compiled-modules=existing --project="$X")
for suffix in "" hot; do
    r="$w/$suffix"
    root="$r/r96"
    numbers=(560 493 584)
    if [ "$suffix" = hot ]; then numbers=(588 597); fi
    cases=()
    for n in "${numbers[@]}"; do cases+=("$root" r96 "$n"); done
    "${cmd[@]}" test/lw_limits.jl "$LIT" "$r/new" "${cases[@]}"
    "${cmd[@]}" -O1 test/lw_hold.jl "$LIT" "$r/new/hold.csv" "${cases[@]}"
    "${cmd[@]}" -O1 test/lw_exchange_components.jl "$LIT" "$root" "$r/new/components.csv" "${numbers[@]}"
    diff -r "$r/observe" "$r/new"
done
"${cmd[@]}" test/lw_linear.jl "$LIT" "$w/r96" "$w/repeat" 560 493 584
python3 -B test/check_lw_linear.py "$w/r96" "$w/repeat" "$w/again" --history "$w/history.gz"
for f in profiles exposure; do cmp "$d/$f.csv" "$w/again/$f.csv"; done
```
