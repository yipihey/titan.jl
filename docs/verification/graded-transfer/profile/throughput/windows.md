# Time spent advancing the hot core

These [worker windows](windows.csv) sample different epochs, meshes
and solver revisions. They do not isolate a grid or code speedup.
The elapsed cost sums solver wall times including retries. It excludes
checkpoint writes and startup. The 107 window ends before step 964,
which was suspended during another experiment. Also exclude step 1001
of 107 because the offline experiment below borrowed its CPU slot.

| Run and accepted steps | Physical s | Wall s | Physical s per wall s | Net mass gain (M☉/yr) |
|---|---:|---:|---:|---:|
| 107, 927–963 | 47,585 | 2,208 | 21.55 | 0.1680 |
| 108, 565–593 | 214,200 | 2,865 | 74.77 | 0.1629 |
| 109, 1181–1280 | 1,840,937 | 1,956 | 941.10 | 0.1207 |

Mass gain uses the difference of enclosed gas masses inside the same
original face 24 (8.82588 R☉), divided by elapsed physical time in
Julian years. This face lies outside every reported shock in these
windows. Run 108 has no shock marker in this interval. In Run 107
the selected surface gains 0.000424 M☉ against 0.000253 M☉ inside
the fixed sphere. These measure different volumes. Neither gives
a long-term stellar growth rate. The Run 109 window covers just
21.3 days. Even at that throughput a year would take 9.3 wall hours.
Stellar evolution will need much larger physical steps as the state
permits. These measurements cannot predict when that becomes possible.

The largest accepted error component was H₂ in 108 of 166 steps
and ionized hydrogen in another 23. All 332 accepted TR-BDF2
stages needed two gas solves. Transfer and GMRES counts include
retries, including five rejected attempts in 109.

## Run 108 memory

[Live samples](allocations.csv) match every solver row in the window.
Julia allocated 25.12 GB cumulatively with a median of 853 MB per step.
Peak process RSS stayed at 3.149 GB. This high-water mark cannot
measure changes in current resident memory. Garbage collection took
2.43 s out of 2,864.61 s (0.085%). Memory traffic and allocation
overhead can still cost time. Reducing GC time alone offers little
here. Compare [Metal prediction with CPU correction](../../cloud209/metal/predictor/batches/README.md)
on an earlier Run 108 interval.

To reproduce, collect the counters while the worker is active with
`python3 -B scripts/watch_allocations.py "$run108" "$samples"`.
Keep samples 565 through 593 and verify with
`watch_allocations.validate_history` against the solver ledger and
the SHA-256 of provenance.json. Generate the table from the original
worker directories with

```sh
python3 -B scripts/graded_throughput.py "$run107" "$run108" "$run109" "$new_csv"
```

## Adaptive CPU replay in Run 109

Use a clean 3e6290b1 solver with the original Manifest and H₂ tables,
one Julia and one BLAS thread. The scripts are in the audit checkout.

```sh
julia --project="$solver" --startup-file=no --compiled-modules=existing -t1 scripts/graded_line_interval.jl "$tables" "$run109" "$new_dir" 1258 adaptive 5
```

The [input hashes](late/inputs.csv) cover checkpoints 1258–1263.
The control reproduced states and energy ledgers 1259–1262 exactly.
The scheduled output lands midway through the archived step 1263,
so that last step is deliberately shorter. Both paths start cold.
Exclude each first step for elapsed cost because the control compiled
for 75.10 seconds. Report work and energy across the full interval.

The trial changes only `h2_iteration` to `midpoint_secant` and
`h2_local_start` to true. The midpoint correction helps predict
the endpoint radiation field. A predicted gas solve cannot close
the step. The solver refreshes the field and checks both original
closure criteria. See the [earlier controls](../../options/README.md).

| Five [steps](late/steps.csv) | Control | Trial |
|---|---:|---:|
| Transfers | 26 | 21 |
| Newton iterations | 55 | 53 |
| GMRES iterations | 332 | 300 |
| Worst line closure defect | 1.16e−9 | 8.16e−10 |
| Signed energy imbalance (erg) | +1.18e35 | +9.80e34 |
| Last four advances (wall s) | 71.93 | 54.69 |

Both advanced 78,896.21778 s. The largest relative step difference
was 9.38e−8 including the shortened output step. Integrated H₂ escape
was 1.62925126044e41 erg on both paths to the precision shown.
The [final profiles](late/profiles.csv) differ by up to 1.81e−13
relative in density and by 4.64e−8 K, 9.05e−7 cm/s, 1.34e−11 in
H₂ abundance and 1.49e−12 in level fraction in absolute terms.
Reloading trial step 1261 reproduced both remaining states exactly.

The 24.0% warm saving comes from one ordered pair on a shared laptop.
It measures the two CPU options together. It cannot be added to the
Metal result because both can reduce the same population iteration
work. This short experiment does not establish long-term accuracy.

## Does Metal still help with the improved CPU iteration?

Repeat the same [interval](hybrid/inputs.csv) with both CPU options
enabled throughout. The [CPU records](hybrid/steps.csv) match the
previous trial on every numerical field and work count. The second
path (`both`) also uses the [Metal predictor](../../cloud209/metal/predictor/README.md)
on each transfer, with Float64 CPU correction and final diagnostics.

| Steps 1260–1263 | Optimized CPU | CPU plus Metal |
|---|---:|---:|
| Wall seconds | 57.334 | 57.880 |
| Julia allocations (GB) | 1.276 | 1.258 |
| Transfer calls | 16 | 16 |
| CPU population passes | 24 | 32 |
| GPU prediction seconds | 0 | 1.957 |

The [pass counts](hybrid/backend.csv) exclude final diagnostic sweeps.
Each warm step required six CPU passes alone and eight with Metal.
No fallback occurred. Local population estimates can already be close
to convergence. The aggregate counts cannot identify which estimates
were displaced. A useful follow-up would separate transfers by whether
they received a local estimate. This one ordered pair shows no speed
benefit from predicting every transfer. It does not resolve a 1% timing
difference. The excluded CPU and hybrid first steps took 183.96 and
19.18 s including 167.66 and 2.36 s of compilation in the same process.

Across five steps, the largest relative timestep difference was
7.58e−12. The integrated escaped H₂ energies differed by 1.91e−14
relative. Signed energy imbalances were +9.796e34 and +9.793e34 erg.
The [endpoint profiles](hybrid/profiles.csv) differed by at most
2.19e−10 K and 9.44e−15 in H₂ abundance. The hybrid restart matched
both states exactly with the same backend. Cross-backend restart
equivalence remains unverified. Exclude Run 107 step 1002 from timing
studies because it yielded its CPU slot.

Use the same Run 109 solver as above and the separate GPU environment.

```sh
export JULIA_LOAD_PATH="@:$gpu:@stdlib"
julia --project="$solver" --startup-file=no --compiled-modules=yes -t1 scripts/graded_metal_adaptive.jl "$tables" "$run109" "$new_dir" 1258 5
python3 -B -m unittest discover -s test -p 'test_graded_throughput.py'
```
