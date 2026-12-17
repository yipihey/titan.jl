# Why Run 76 cut step 134 by a factor of 32

[Work by solve](work.csv) · [Archive](step134.tar.xz) · [Gravity audit](../README.md)

The [follow-up experiment](block/README.md) solves the coupled LW
equations and compares endpoint positivity and gas errors under
timestep refinement.

This is the older 100-shell calculation at 638.64 K and 4.34946 Myr.
The first shell extends from zero to 0.03 solar radii. These probes use
120003318eaebd428f903c4f692fac9b82441a35. They are independent of
the [later infrared experiment](../../matched/README.md).

## Time integration and work

The replay recovered both HDF5 checkpoints exactly, including the
controller, with the original proposal from step 133. The step ledger
reports 12 accepted Newton iterations, five rejected proposals and
9,846 GMRES iterations. The latter include 9,591 from eight failed
Newton solves (including backward Euler attempts). Each failed solve
used 24 Cauchy fallback steps in 25 iterations. No failed solve had
a correction where only the LW update exceeded tolerance. The final
largest weighted residual was in the molecular fraction equation
(row 19) five times, visible energy (8) once and LW energy (10) twice.
The largest residual identifies what remains after a failed search.
The directions rejected earlier tell a different part of the story.

Doubling GMRES capacity from 40 to 80 reproduced the original decisions,
fields and budgets. All 413 positive-length solves met their internal
linear residual estimates in at most 39 iterations. On the eventually
accepted 1.36035 × 10⁷ s step the embedded error was 3.28 × 10⁻⁵
from infrared energy. LW contributed 5.68 × 10⁻¹¹ against a limit of 1.2.

## Failed direction at Newton iteration two, first attempt

Titan's active set can hold a draining, weak radiation energy fixed even
above its positivity floor. Here it fixed central LW energy at
2.23715 × 10⁻²¹ erg cm⁻³. The next face flux was free to move from
−8.81 × 10⁻²¹ to −1.2044 × 10⁻¹⁰ erg cm⁻² s⁻¹ on the first trial.
The change in the central energy equation agrees with 4πr² θ ΔF to
within 9.6 × 10⁻¹¹ fractionally over the 12 search trials. The inner
area vanishes and θ = 1/2. These are discarded trial states.

The initial trial reduced the norm excluding LW from 3.85 × 10⁻⁴
to 4.28 × 10⁻⁵. The full norm rose to 3,073. All 12 trials had the
same largest defect, central LW energy. The fallback barely reduced
the norm and left the H₂ chemistry residual largest.

Two isolated tests stop after two iterations. Removing the extra LW
drain constraint throughout the probe kept positivity but shortened
the second update to 1/128. In the other test, only on iteration two,
we held both LW energy and flux increments at zero across the grid.
All other increments, the trial length and the equations tested stayed
the same. The full norm fell by a factor of 8.96.

In a third test each rejected first direction with an active LW
energy constraint could try a paired direction with the same damping.
It had to satisfy the full decrease test and could never terminate the
solve. The first six alternatives passed. By iteration seven the largest
non-LW residual was 3.40 × 10⁻⁸. LW energy in shell 28 was still at
2.66 × 10⁻⁶ after 25 iterations. The solver rejected this attempt
after 1,492 GMRES iterations, up from 1,115.

Keep this diagnostic out of production. A useful next experiment is to
solve the LW energy and flux block together at the updated gas state,
checking the full coupled residual again. Judge any provisional error
by its cumulative unshielded dissociation exposure, heating, impulse and
energy imbalance, as in the [earlier trials](../../../README.md).
The line-search results only establish the failure mechanism for this
proposal. The direction test does not establish an accurate weak field.

## Verification

From this verification checkout use Python 3.11+ and HDF5 command
line tools. The archive includes only a subset of the original run.
Checkpoint 138 is present for the runtime record. The physical start
is always checkpoint 133. The shortened solver ledger in the seed
contains the reference row for step 134 only.

```sh
set -eo pipefail
export PYTHONPATH=scripts
p=docs/verification/lw-predictor/origin/chemistry/span/native/collapse/thermal/dissociation
out=$(mktemp -d)
here="$p/forces/retry"
(cd "$here" && shasum -a 256 -c archive.sha256)
tar -xf "$here/step134.tar.xz" -C "$out"
d="$out/issue134"
(cd "$d/seed" && shasum -a 256 -c ../retry134.sha256)
python3 -B test/check_native_retry_work.py "$d/seed" "$d/retry134" | cmp - "$here/work.csv"
python3 -B test/check_native_linear_width.py "$d"
```

To rerun the probes use Bash, Julia 1.12.6 and the exact runtime
record in `seed/latest.toml`. Follow the [replay guide](../../README.md)
for `IR`, `LIT` and `root`. The archived 71-shell run contains an identical
solver source tree. Only that source is reused, never its state.
Each probe runs in a separate Julia process and checks the source
digests of the methods it instruments. The two-iteration probes and
single-solve probe deliberately stop before advancing the clock.

```sh
cp -R "$root/z71/source" "$d/seed/source"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
j=(julia --startup-file=no --project="$IR" --compiled-modules=existing)
"${j[@]}" test/native_retry_trace.jl "$d/seed" "$LIT" "$out/retry134" 134
"${j[@]}" test/native_linear_width.jl "$d/seed" "$LIT" "$d/retry134.sha256" "$out/width80" 134 80
"${j[@]}" test/native_search_probe.jl "$d/seed" "$LIT" "$out/search134"
"${j[@]}" test/native_search_probe.jl --free-lw "$d/seed" "$LIT" "$out/free134"
"${j[@]}" test/native_search_probe.jl --paired "$d/seed" "$LIT" "$out/paired134"
"${j[@]}" test/native_paired_stage.jl "$d/seed" "$LIT" "$out/stage134"
for name in result pairs updates; do
    cp "$out/stage134/$name.csv" "$out/$name.csv"
    cmp "$out/$name.csv" "$d/$name.csv"
done
for name in search free paired; do
    cp "$out/${name}134/search.csv" "$out/$name.csv"
    cmp "$out/$name.csv" "$d/$name.csv"
done
python3 -B test/check_native_retry_work.py "$d/seed" "$out/retry134" | cmp - "$here/work.csv"
python3 -B test/check_native_linear_width.py "$out"
```
