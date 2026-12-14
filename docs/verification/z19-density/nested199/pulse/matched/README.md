# Comparing the inner profiles at 447,762.706 yr

The central temperature in Run 57 at step 41 lies well above the
two Run 58 samples bracketing it. Use the exact two-part clock of
the former to measure this difference without interpolating the
latter. The target is 14130316376957.57 s with a low part of −0.000392913818359375 s.
The latter term is below one spacing of the former.

Start Run 57 at step 40. Reproduce the entire step to 41, then repeat
it in two equal parts. Start Run 58 at step 44. First reproduce the
entire step to 45, then return to 44 and solve just the first
220800345215.5113 seconds with one or two intervals. These intervals
both end at the same target. The two histories have different starting
times and different accumulated errors. The controls reproduce the
original HDF5 datasets, including the angular field and the controller.
All four replays remain separate from the two live directories.

## Results

| [Last interval](summary.csv) | T at 100 shells (K) | T at 199 shells (K) | Difference (K) | Fine central density relative to coarse, minus one |
|---|---:|---:|---:|---:|
| One step | 158.868 | 142.506 | 16.362 | −15.19% |
| Two equal steps | 158.689 | 142.447 | 16.242 | −15.10% |

The discrepancy extends beyond the first shell. Using the two-step
results, the [mass-weighted temperature](shells.csv) inside 0.03739 pc
is 15.14 K higher on the coarse grid. Inside 0.1361 pc it is 5.95 K
higher. Inside the original pressure-fit radius of 1.0752 pc it is
only 0.40 K higher. Cumulative escaping H₂ energy at the common clock
is 0.30% higher on the fine grid. This integrates each run from zero
through its own preceding checkpoint and adds only the replayed
interval. Total emission is a poor predictor of central agreement here.

Shell rows use the original 100 control volumes. Merge the two
children before dividing by volume for density or by gas mass for
temperature. Fields with sphere in the name integrate from zero to
the indicated face. Densities are in g cm⁻³, masses in g or solar
masses as marked and outward velocity in cm s⁻¹. Centre temperatures
are the saved values directly.

Time sampling and the last step alone cannot explain the mismatch.
The pressure fit inside its fixed boundary, the radial resolution
and the preceding timesteps all differ. Disentangling them requires
repeating a longer interval at common time resolution. In particular,
the 100-shell solution may have missed a narrow pulse. There is no
evidence here that one of the two histories is converged.

## Longer comparison

The [first 14 targets](longer/README.md) already show substantial
divergence before 291,000 yr, followed by a rapid compression in
the separate fine replay.

The [schedule](targets.csv) starts at the last common saved time,
step 34 in both histories. Subdivide each Run 57 interval through
step 41 into four equal durations. The 28 mandatory times are shared.
The solver on either grid can take additional steps between them.
This design tests sensitivity to earlier timesteps while preserving
the different initial fits. It cannot isolate spatial truncation error
by itself. The schedule is an input to a separate experiment.

## Reproduction

Use the [pulse inputs](../README.md) and the Julia environment on
[Run 57](../../../README.md), with j pointing to the same solver
project. Select a fresh output path. The original run names here
are RUN for 100 shells and FINE for 199. Datasets and solved clocks
are checked independently of solver wall times and allocation counts.

```bash
f=docs/verification/z19-density/nested199/pulse
u="$OUT/replay"
mkdir "$u"
"${j[@]}" scripts/refine_cloud_step.jl "$TABLES" "$RUN" "$u/base" 41 1 2 --radiation
"${j[@]}" scripts/refine_cloud_step.jl "$TABLES" "$FINE" "$u/fine" 45 1 2 --radiation \
  --window-s=220800345215.5113 --exact-window
python3 -B test/check_supported_window.py "$RUN" 41 "$FINE" 45 \
  "$p/prefix.sha256" "$f/pin/prefix.sha256" "$u" "$u/paired"
for name in summary shells
do
  cmp "$u/paired/$name.csv" "$f/matched/$name.csv"
done

# Longer experiment. Use fresh paths and one Julia thread per job.
v="$OUT/longer"
mkdir "$v"
"${j[@]}" scripts/cloud_retry_window.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$v/base" 34 41 4 \
  --clock-from "$RUN" "$p/prefix.sha256"
"${j[@]}" scripts/cloud_retry_window.jl "$TABLES" "$FINE" "$f/pin/prefix.sha256" "$v/fine" 34 41 4 \
  --clock-from "$RUN" "$p/prefix.sha256"
```
