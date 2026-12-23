# Run 108 H₂ iteration through the dissociation region

The [12-step continuation](branch/README.md) starts from the later
checkpoint 681 and checks the accelerated worker against Run 108.

The [live stages](live_stages.csv) and [worker totals](../../profile/allocations/dense.csv)
show two solves per stage at steps 640–666. Each step made five
transfers and reused one cached field, accounting for both initial
fields and four refreshes. There were no rejected attempts or missing
refreshes. The first thermal defect never exceeded 1.564e−7. With
secant iteration and a 1e−6 tolerance, the extra solve in each of
54 stages therefore follows from the relative line energy check.
This is an inference from the acceptance rule. The live data do not
record the first relative defect.

## Four accepted steps

Start both calculations at checkpoint 639. Use the same optimized
solver aae10932. Control uses the archived secant settings. Trial
(`both`) extrapolates the midpoint field to start the endpoint gas
solve and enables local population starts for intermediate iterations.
The endpoint still requires a fresh transfer from LTE, both line
closure tests and the usual gas and energy checks. The experiment
does not separate the two iteration changes.

Control reproduced saved states 640–642 exactly. Both paths reached
a common output time midway through archived step 643, after
4446.61620199241 s. The final step is shortened for output.
Neither path rejected an attempt. [Steps](steps.csv) and
[stage details](detail.csv) give the following totals.

| Measure | Control | Trial |
|---|---:|---:|
| H₂ transfers | 21 | 17 |
| Newton iterations | 44 | 44 |
| GMRES iterations | 208 | 209 |
| Peak closure defect | 4.403e−10 or less | 3.158e−10 or less |
| Escaped H₂ energy (erg) | 9.17256109574143e39 | 9.17256109574145e39 |
| Signed energy imbalance (erg) | +1.15250e35 | +1.15762e35 |
| Last three steps (wall s) | 248.345 | 168.085 |
| Last three steps (Julia bytes allocated) | 2275761904 | 2215900112 |

The warm interval starts at the same time on both paths. Excluding
the first step removes compilation and the initially empty transfer
cache. The 32.3% wall time reduction is a single ordered comparison
on a shared laptop. Each endpoint prediction saved one transfer.
The unchanged Newton count and small change in allocations suggest
that reducing transfer work accounts for most of the difference.

Maximum [endpoint differences](profiles.csv) are 2.52e−14 relative
in density, 6.53e−9 K in temperature, 8.20e−8 cm/s in velocity,
5.59e−13 in H₂ fraction, 8.96e−13 in HD fraction and 5.24e−14
in level population fraction. The largest thermodynamic differences
occur in shell 62 and the largest abundance differences in shell 63.
These values measure short interval sensitivity only.

Reloading the trial at 641 with fresh workspaces reproduced both
subsequent states exactly including the next timestep. The empty
cache required one extra transfer. Run 107 yielded its CPU slot
during step 1049, which should be omitted from timing studies.

## Reproduce

Use Julia 1.12.6, the original Manifest, verified tables, one Julia
thread and one BLAS thread. Use a fresh output directory. Save the
[checkpoint hashes](inputs.csv) and compare against this record.

```sh
julia --project="$qfast" --startup-file=no --compiled-modules=existing -t1 scripts/graded_line_interval.jl "$LIT" "$Q" "$out" 639 adaptive 4
awk -F, 'NR==1||($1>=640&&$1<=666)' "$Q/h2_stages.csv" > "$out/live_stages.csv"
python3 -B -m unittest test.test_graded_lines test.test_allocation_windows
```
