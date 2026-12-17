# What limited the timesteps after Run 92 step 77?

[Control attempts](control.csv) · [Hold attempts](hold.csv) · [Work and differences](results.csv) · [Replay checkpoints](growth.tar.xz)

The control retried five times. Temperature in shells 66, 65 and 64
set the first three rejected estimates. Density in shells 68 and 67
set the next two. All five nonlinear solves converged. The largest
normalized Lyman–Werner (LW) contribution across all eleven attempts
was 1.96e-13 or less. The time error target is 1 with acceptance through
1.2. Relaxing only the LW timestep criterion would save zero retries.

The time estimator adds 5% of total endpoint radiation energy to each
group energy before taking logarithms. Very small variations can round
to zero. The largest endpoint unshielded forward dissociation rate
times the accepted duration was 1.04e-8 or less. Neither measurement
certifies the weak field, bounds a pulse between samples or measures
the cost of converging the nonlinear equations. See the separate
[Newton stopping tests](../../lw-predictor/origin/chemistry/span/native/collapse/thermal/dissociation/matched/density/weak/README.md).

## Experiment

The control regrew the step by 20% immediately after a successful retry.
The experimental controller capped growth at unity for that proposal
only, allowing further shrinkage. All physical equations and tolerances
were unchanged. The solver checkout and live run are unchanged.

| Policy | Steps | Retries | Linear iterations (lost on retries) | H₂ transfers | Recorded step time (s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Control | 6 | 5 | 448 (223) | 56 | 132.47 |
| Hold | 6 | 2 | 308 (92) | 38 | 93.02 |
| Cap at interval / 16 | 17 | 0 | 401 (0) | 52 | 117.29 |
| Cap at interval / 32 | 33 | 0 | 712 (0) | 99 | 248.74 |

All four replays start from the same step 77 checkpoint and finish
at exactly 1.35e14 s including the low clock part. The cap cases use
the native controller. The last nominal interval divides into two
half steps in each. The control matches Run 92 in HDF5 through step
82. The target shortens step 83. Both coarse policies took 76 accepted
Newton iterations. The hold saved 31.25% of total linear iterations.
Times are single measurements on a shared machine with occasional
pauses for other checks. Use the work counts for comparison.

## Differences from the finest replay

| Policy | Max ΔT (K) | Max ΔT/T | Max Δρ/ρ | Max absolute ΔxH₂ | Relative escaped H₂ energy difference |
| --- | ---: | ---: | ---: | ---: | ---: |
| Control | 0.772 | 0.345% | 0.331% | 9.98e-6 | 0.0423% |
| Hold | 1.088 | 0.489% | 0.460% | 1.25e-5 | 0.0543% |
| Cap at interval / 16 | 0.064 | 0.033% | 0.028% | 1.02e-6 | 0.0042% |

All differences are magnitudes. Spatial maxima are taken independently
at the endpoint. The last column uses the signed stage integrals over
the full interval. The hold approaches the nominal 0.5% time tolerance
in temperature. This tolerance controls a local curvature estimate and
does not bound accumulated error. The two finer calculations agree more
closely. For this interval even the 17-step calculation used less linear
work than the control. Retain the hold as a diagnostic pending checks
during rapid molecular formation and at other spatial resolutions.

## Reproduce

Use the [parent setup](../README.md) including the extracted pressure
archive, solver C and single-threaded libraries. Set LIT to the original
H₂ and CIA input directory. The checker uses h5diff and h5dump.

```bash
out=docs/verification/pressure-precision/growth
(cd "$out" && shasum -a 256 -c archive.sha256)
tar -xf "$out/growth.tar.xz" -C "$work"
python3 -B test/check_cloud_growth.py "$p/angular" "$work/growth" | cmp - "$out/results.csv"
for arm in control hold; do cmp "$work/growth/$arm/attempts.csv" "$out/$arm.csv"; done
```

For a fresh replay the driver checks both solver source digests and
the starting checkpoint. It instruments the estimator and growth cap
in memory. Each case reloads the checkpoint in the same Julia process
after a separate warmup step. Wall times will differ.

```bash
julia --startup-file=no -t1 --compiled-modules=existing --project="$C" \
    test/probe_cloud_growth.jl "$p/angular" "$LIT" "$work/repeat-growth" warm control hold ref16 ref32
python3 -B test/check_cloud_growth.py "$p/angular" "$work/repeat-growth"
```
