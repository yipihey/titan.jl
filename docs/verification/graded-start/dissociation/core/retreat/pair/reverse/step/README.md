# Coupled reverse-rate trial at Run 108 step 640

The [local arithmetic study](../README.md) motivated this isolated
experiment. The control reproduced the full saved endpoint exactly.
Both processes advanced 1222.8000831027564 s from checkpoint 639 on
the original proposal, with no rejections. The factored trial left
the timestep controller and all convergence criteria unchanged.

| Warm measurement | Control | Factored |
|---|---:|---:|
| Newton iterations | 11 | 11 |
| GMRES iterations | 60 | 60 |
| H₂ transfers | 6 | 6 |
| Wall seconds | 134.211 | 134.435 |
| Allocated bytes | 827684240 | 827735280 |
| Proposed next step in s | 1310.104291002 | 1310.104290995 |

Each measurement follows one compilation run in its own process.
Both passes start from the same initial state with fresh workspaces.
The two endpoints within each process matched exactly. The original
continuous run reused one transfer and needed only five evaluations.
Comparing to that wall time would confound cache reuse with arithmetic.
One warm pair cannot establish a timing difference of 0.17%.

The largest absolute changes relative to control were 3.48e−11 K in
temperature, 5.05e−15 in H₂ fraction and 5.86e−15 in HD fraction.
Both trials gave 2.52241332e39 erg of escaping line energy and a
signed energy imbalance of about −2.038e34 erg. The largest final
line mismatch was below 3.90e−10 against a configured 1e−6 tolerance.
See the raw [control](control/states.csv) and [trial](factored/states.csv)
records. The stage data show identical iteration counts at each stage.

There is no speed case for adopting this change from this sample.
The test does not establish convergence of the underlying species
equations, Jacobian accuracy or behavior over many steps. It retains
the original log expression for nonpositive abundances, extreme log
constants outside the previously audited range |ln K| < 680 and
products outside normal Float64 range. The trial recomputes partition
data and checks the reconstructed ln K on each eligible call, including
automatic differentiation. A first attempt used the default Dunham
spectrum and stopped at this check. Both completed trials use the
configured RACPPK spectrum. A future implementation should reuse the
existing partition calculation and test the full temperature range.

## Reproduce

Use the [archive environment](../../README.md), one CPU and fresh
directories. The factored process replaces two methods in memory
after checking the archived source digest. Run only as a standalone
experiment. Keep trial.h5 separate from managed checkpoints. Run 107
yielded a core during step 1046, which should be omitted from timings.

```sh
for mode in factored control; do
  julia --project="$solver" --startup-file=no --compiled-modules=existing -t1 scripts/graded_reverse_step.jl "$tables" "$run108" "$out/$mode" "$mode"
done
python3 -B -m unittest test.test_graded_reverse_step test.test_graded_reverse
```
