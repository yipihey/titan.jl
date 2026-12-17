# What limited the timesteps after Run 92 step 77?

The [acceleration replay](acceleration/README.md) measures a second
growth rule and compares milestone timing with Run 93.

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

## A different limit during molecular formation

[Stage counts](limits.csv) · [Molecular history after step 117](extension.csv) · [Run 92 extension](post.tar.xz)

From steps 113 through 125 the live trajectory had zero retries. The
iteration cap controlled **all 13** saved timestep proposals. At step
124 the error history alone suggested a factor of 1.0025. The actual
factor was 0.75. At 125 the two factors were 1.272 and 1.0.

The controller uses the larger of the two stage totals. In this interval
the totals include multiple Newton solves against successive estimates
of the H₂ line exchange. There were 12 such solves at step 113 and 19
at step 125. The mean iterations per solve remained between 2.789 and
3.063. This is why the displayed total of 53 Newton iterations at 125
is compatible with an average of only 2.79 per solve. Stage ledgers
alone cannot recover the slowest individual solve.

For these steps both branches of the iteration rule use 16 divided by
the larger stage total, limited to the range from 0.75 to 1 for error
at least 0.5, and fixed at 1 for lower error. Each of those constants
is inherited from the running solver. The checker restricts this
reconstruction to the branch observed here. The reconstructed proposal
agrees with every saved checkpoint, and the next accepted duration
matches exactly through step 125. Relaxing LW time error alone cannot
remove a cap imposed by accumulated solver work.

By step 125 central xH₂ is 0.85377, central temperature 1145.19 K,
and density 9.15e-13 g cm⁻³. The 53 complete central shells above
half molecular contain 0.908 solar masses of gas. The peak unshielded
LW forward rate times the step duration at this endpoint is 2.30e-8.
These are the original Run 92 samples, separate from the replays.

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

For the second interval first restore the [molecular archive](../molecular/README.md)
through 117. Use the same work directory. The extension supplies only
the eight additional checkpoints and the updated profile and ledger prefix.

```bash
out=docs/verification/pressure-precision/growth
tar -xf "$out/post.tar.xz" -C "$work"
r="$work/post"
cp -R "$work/molecular/ck/." "$r/ck/"
cp "$work/molecular"/{Manifest.toml,boundary.toml,config.toml,provenance.json} "$r/"
python3 -B test/check_cloud_growth.py --stages "$r" | cmp - "$out/limits.csv"
python3 -B scripts/cloud_molecular_history.py "$r" "$r/pin" > "$work/full-post.csv"
head -54 "$work/full-post.csv" | cmp - "$out/../molecular/run92.csv"
{ head -1 "$work/full-post.csv"; tail -8 "$work/full-post.csv"; } | cmp - "$out/extension.csv"
```

To test the role of accumulated iterations independently, record
individual calls in both stages from checkpoint 116. The experimental
arm replaces just the iteration count used for timestep growth with
the maximum count of any single Newton solve in the current attempt.
All calls still count toward the reported work. Each arm must reach
1.373186e14 s. See the [per-solve measurements](coupling/README.md).

```bash
julia --startup-file=no -t1 --compiled-modules=existing --project="$C" \
    test/probe_cloud_growth.jl --stages "$r" "$LIT" "$work/coupling" warm control individual ref8 ref16
python3 -B test/check_cloud_growth.py --coupling "$r" "$work/coupling"
```
