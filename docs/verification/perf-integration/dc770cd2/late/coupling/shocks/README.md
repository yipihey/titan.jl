# Momentum reconstruction, late H₂ transfer and allocation audit

## Eulerian shock tests

The [parent replay](../README.md) restored several older numerical
choices. Here the underlying solver is 7a3b90d2 with the same archived
mixing, buoyancy, drag and slab opacity in all three trials. Only the
momentum interpolation varies. These are offline comparisons.

* [slab828](slab828.csv) retains the upstream momentum limiter.
* [moment829](moment829.csv) uses the archived velocity slope.
* [bounded](bounded.csv) starts from moment829. It moves the face
  reconstruction towards the upwind velocity only if kinetic transport
  would cool the gas. With other quantities held fixed, kinetic heating
  varies linearly with that velocity. When the donor gives nonnegative
  heating, solve for the zero of that line. If neither endpoint works,
  keep the one giving less cooling. This does not guarantee positivity
  for arbitrary mass fluxes. [Unit checks](limiter.jl) cover both signs
  and derivatives away from the switches.

The planar Sod run has two fixed walls and evolves to 0.2. Each
relative L1 error uses cell widths and exact values at cell centers.
At 400 cells the density errors are 0.346%, 0.355% and 0.357% in
the order above. Across the three methods at 60, 100, 200 and 400
zones the largest relative mass and total energy errors were below
4e-16 and 6.5e-13. This checks the closed system. The spherical Noh
test has imposed inflow, so these conservation numbers do not apply
to it.

In spherical Noh the inner face is at the origin. At 400 zones all
three recover the shock position within 0.41%, with a temperature
excess of about 3% in the median over 0.3–0.8 shock radii. **Wall
heating persists.** The central temperature excess is 47–49%, and
the central density is only 64–65% of the analytic plateau. At 60
zones the median temperature excess is about 21%. These data do
not support using the central cell as an accurate thermometer or
assuming a 60-zone grid is adequate for a shock.

## Frozen Run 110 profiles

[Signed powers](power.csv) are in erg/s, positive for gas heating.
They evaluate the spatial operator at the same checkpoint without
advancing it. The kinetic term includes velocity reconstruction and
the divergence of the excess energy transported by the donor. The
internal fluxes cancel to roundoff. The gas-row check reports the
largest mismatch between the change in thermal residual and the
opposite change in kinetic heating, alongside the local gross terms
at that location. Shell 117 at step 4463 changes from 1.40e22 to
8.82e34 erg/s of kinetic heating when switching from upstream to
archived reconstruction. Artificial viscosity contributes 6.60e36
erg/s there and is unchanged. The bounded trial preserves the latter
reconstruction at that shell. It reduces the negative contribution
at shell 4 from −5.39e15 to roundoff, negligible beside 3.81e31
erg/s of compressive heating. This is a sign check, not evidence
that this correction solves central wall heating.

## Upstream c34f37e3

On the unmodified upstream [restart](upstream-stages.csv), a failed
held-field gas check returns earlier. The fifth TR attempt uses 11
Newton iterations versus 35 previously. The step still falls back to
1559.74 s backward Euler. A small update alone does not prove that
a subsequent solve must stagnate. The upstream cutoff at 0.001 of
the Newton tolerance remains a heuristic.

With the bounded reconstruction and the other parent replay changes,
both the [control](control-steps.csv) and [updated build](steps.csv)
accepted 13 steps over 413000 s (1.148e-8 initial free-fall times).
Each used 129 Newton and 1017 GMRES iterations and 53 H₂ transfers.
Excluding the first step and the duplicate exact restart, warm time
was 667.83 versus 640.21 s. This 4.1% difference is a single laptop
comparison. The [upstream change](upstream-end.csv) shifted temperature
by at most 3.06e-10 K and H₂ fraction by 2.08e-14. [end.csv](end.csv)
instead compares the parent moment829 run with the updated bounded run.
These intervals preceded the EOS code change.

## Allocation audit

The [original](before/phases.csv) and [simplified](after/phases.csv)
ion derivative code both reproduced the bounded c34f37e3 step 4465
checkpoint exactly on cold, warm and sampled passes. The scalar
Jacobian path captured reassigned variables and boxed arithmetic in
Julia. The new path shares the typed batched product for every number
of active columns. It preserves the fallback for nonfinite inputs.

| Warm advance | Original | Simplified |
|---|---:|---:|
| Allocation count | 72,852,243 | 4,600,786 |
| Cumulative bytes | 2,050,116,032 | 899,190,800 |
| Wall seconds | 55.32 | 53.91 |
| H₂ transfer seconds | 41.67 | 40.91 |
| Process peak RSS, decimal GB | 13.80 | 14.28 |

The peak includes compilation and did not improve. Phase totals
come from Julia counters. Allocation stack samples are stochastic
and should only be used to locate work. The transfer meter includes
a cached call. The solver counted four fresh transfers and one reuse.

## Reproduce

Use one Julia worker, serial BLAS and the [parent instructions](../README.md).
Set S to this directory, ROOT to the integration checkout, and WORK
to a fresh output directory. Prepare slab828 and moment829 exports
as described there. For bounded833 additionally apply bounded.patch
after moment829 using git apply --unidiff-zero. For the updated build
apply the same sequence starting from c34f37e3. Use a separate Julia
project for each export. From ROOT, set BUILD to the export and CASE
to slab828, moment829 or bounded833.

```sh
julia --startup-file=no --project="$BUILD" scripts/eulerian_shocks.jl "$WORK/$CASE.csv" 60 100 200 400
julia --startup-file=no --project="$BUILD" "$S/power.jl" "$LIT" "$B" "$WORK/$CASE-power.csv"
# After all three cases
python3 -B "$S/verify.py" "$WORK" > "$WORK/power.csv"
```

Use the parent interval.jl and compare_cloud_states.py commands for
the two bounded exports. Set INTERVAL to the updated output directory.
Run the following using the updated bounded build before and after
copying src/eos/EquilibriumLifts.jl from ROOT into the same relative
path in the export. Choose a fresh PROFILE directory for each run.

```sh
julia --startup-file=no --project="$BUILD" "$S/limiter.jl"
julia --startup-file=no --project="$BUILD" scripts/graded_allocations.jl "$LIT" "$B" "$PROFILE" 4465 sample "$INTERVAL"
```

## Regression scope

The integrated branch passed 10962 fast checks plus 87 gates, 15980
checks in the five named suites below, 961 checks in the unified EOS
suite and 72 exact H₂ reuse checks. Counts overlap. The bounded
offline reconstruction separately passed 1086 limiter checks. The
complete extended test suite was not run.

```sh
julia --startup-file=no --project=. test/runtests.jl --fast
julia --startup-file=no --project=. test/runtests.jl test_v2_perf_improvements.jl test_lresp_exact_second_order.jl test_phase1.jl test_h2_transfer.jl test_central_transport.jl
julia --startup-file=no --project=. test/runtests.jl test_eos_unified.jl
julia --startup-file=no --project=. test/test_h2_reuse.jl "$LIT"
```
