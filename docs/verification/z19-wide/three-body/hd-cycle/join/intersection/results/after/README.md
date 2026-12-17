# IR sets the timestep after an exact output clock

[Four attempts](attempts.csv) · [Per-variable peaks](errors.csv) · [Accepted record](check/sequence.csv)

This is the offline combined experiment after the
[matched interval](../README.md). Step 500 here has no relation to
the same step number on any managed run. The exact output time forced
a sequence of shortened steps. After arriving with Δt = 0.0770 s,
the next 39 accepted steps advanced only 2,748.1 s. This history is
very different from the successful full proposal of 2,341,101 s.
The comparison does not establish what excites the radiation response.

The instrumented retry from checkpoint 499 reproduced checkpoint 500,
including both time words and controller history, with 39 GMRES
iterations. Each proposal completed its nonlinear solves. The IR
timestep estimator rejected the first three. Its maximum moved from
shell 25 to 24 to 22 to 21 as the step shrank. The normalized peak
changed from 1.3265 to 1.4110 to 1.3495 to 1.1444. The existing
acceptance limit is 1.2. The last accepted duration was 85.634 s.

The maximum from any other component was 4.58 × 10⁻⁸. The LW term
rounded to zero on all four attempts. Its energy density is so small
relative to the shared logarithmic offset that the logged sum cannot
resolve every change. Zero here says nothing about the photon flux
itself. Loosening the LW time tolerance would leave all four decisions
unchanged at these states.

Both artificial extensions were stopped after this sample and before
the optional second time target. They had already crossed 2,000 K.
Their clock recovery cost is a reason to avoid imposing such a
comparison schedule on the managed calculation.

## Reproduce

Use the [parent environment](../README.md) and its extracted
`$work/steps` cloud inputs. The Julia observer checks the source digest of
the error estimator, requires exact agreement with the saved endpoint
and logs the peaks in each completed estimate. To regenerate the input
checkpoints from step 422 give `test/hd_crossing.jl` the option
`--after` in place of `--match` and a fresh destination.

```sh
a="$p/results/after"
julia --startup-file=no --project="$X" --compiled-modules=existing -t1 test/hd_after.jl "$LIT" "$work/steps" "$a/check" "$work/errors.csv"
cmp "$a/errors.csv" "$work/errors.csv"
python3 -B test/check_hd_after.py "$a/check" "$work/errors.csv" "$work/attempts.csv"
cmp "$a/attempts.csv" "$work/attempts.csv"
```
