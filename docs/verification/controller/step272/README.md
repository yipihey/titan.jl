# Cost of a coupled ABN02 step near 2,000 K

The [donor experiment](../../continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/)
at 2596df8 continued from the equal-time checkpoint at step 266.
Step 267 includes compilation in the new process. The next
[17 accepted steps](cost.csv) span 1,432.48 years of collapse
in 703.5 solver seconds. The solver recorded 7,387 GMRES iterations,
97 H₂ transfers and two error rejections. None of these 17 steps
required a Newton retry.

At the end of [step 272](status.toml) the central temperature was
1,964.43 K and the central density was 1.72315e−15 g cm⁻³.
Step 272 took 72.77 s with 657 GMRES iterations and 11 transfers.
The process reported 1.919 GB of cumulative allocations over this
step, 0.363 s of garbage collection and 6.510 GB peak resident memory
since the restart. Step 273 took 102.68 s with 1,118 iterations.
Each of these steps included an error rejection.

The [energy history](../../continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/donor/conservation.csv)
records 3.154e45 erg of escaping H₂ radiation during steps 268–284.
The signed global energy imbalance sums to +1.364e41 erg. Summing
absolute imbalances gives 2.171e41 erg, or 6.88e−5 of the escaping
H₂ energy. This comparison supplies a process scale for a global
accounting check. It cannot detect cancellation between shells.

## Reproduce the operator measurements

Use the original run as RUN, the original solver checkout as SOLVER,
the H₂ data root as TABLES, a fresh directory as FROZEN and this
directory as HERE. Use absolute paths. Start in the analysis checkout
with Julia 1.12.6 and the original manifest installed in SOLVER.
The stored [checkpoint record](latest.toml) fixes the step regardless
of how far the managed run has advanced.

```sh
set -e
(cd "$RUN" && shasum -a 256 -c "$HERE/input.sha256")
record="$HERE/../../continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/donor"
python3 -B scripts/cloud_prefix.py --at-least "$RUN" 284 "$record"
python3 -B scripts/cloud_cost.py "$record" 267 284 | cmp - "$HERE/cost.csv"
cmp "$RUN/Manifest.toml" "$SOLVER/Manifest.toml"
mkdir "$FROZEN" "$FROZEN/ck"
cp "$HERE/latest.toml" "$RUN/config.toml" "$RUN/boundary.toml" "$FROZEN/"
cp "$RUN/ck/ck_000000272.h5" "$FROZEN/ck/"
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
julia --compiled-modules=existing -O2 -t1 --startup-file=no --project="$SOLVER" \
  scripts/profile_cost.jl "$FROZEN" --h2-tables="$TABLES" --stacks
```

The frozen first stage uses the checkpoint's next proposed timestep
before any predictor or rejection. The benchmark checks the endpoint
level populations against a fresh H₂ solve. The operator timings are
the fastest warm calls on a shared machine. They do not include
compilation. Multiplying them by iteration counts cannot recover the
actual cost of adaptive stepping.

## What the benchmark measures

The [timings](timing.txt) give 1.814 seconds per uncached transfer
and 53.605 ms and 1,778,720 bytes per GMRES product. On this seeded
direction the full and GMRES products agreed exactly. This checks
one direction, at one state. The 20.76 MB Newton workspace and
2.00 MB line workspace are much smaller than the 5.95 GB process
peak including compilation.

Of the [1,275 samples inside the GMRES product](samples.txt), 830
included the convection response and 641 included its directional
Jacobian derivative. The counts overlap. The sampled call to
`lresp_dJ` came from the variable nuclear composition path in
`src/hydro/ZoneResponse.jl`. A change confined to the fixed composition
path cannot address that call. Both paths need to retain the effect
of every input on the thermodynamic response, including the nuclear
abundance directions when present.

## Response allocations on this checkpoint

I repeated the frozen test above with the same input, manifest,
Julia flags and random direction. The [shared derivative](shared.txt)
at 12fa668 carries all the nuclear input directions through the same
Jacobian lift as the fixed-composition path. It passed the 160 checks
in `test/test_lresp_exact_second_order.jl` but increased allocations.
The [single-pass assembly](packed.txt) at 7b58d87 builds the output
vectors and matrix in one typed loop. It avoids referencing a
reassigned derivative array from comprehensions.

| Solver revision | Full product (bytes) | GMRES product (bytes) | GMRES product (ms) |
|---|---:|---:|---:|
| 2596df8 | 2,199,920 | 1,778,720 | 53.605 |
| 12fa668 | 2,551,920 | 1,980,240 | 58.417 |
| 7b58d87 | 1,935,920 | 1,640,720 | 54.383 |

The latest variant allocates 7.76% less per GMRES product than the
original. Band assembly allocations rose from 11,133,856 to
11,242,656 bytes. The Newton workspace stayed at 20,758,239 bytes.
Peak resident memory including compilation rose from 5.95 to 6.10 GB
in these individual processes. Each variant passed the exact full versus GMRES comparison
within its own process. This does not compare the vectors between
revisions. The timings show no clear speed improvement. These are
cumulative temporary allocations per call, with no implication for
the peak resident memory of a complete run. Revision 12fa668 was
suspended during parts of the profiling job to share a CPU slot.
Use its byte counts for comparison.

To repeat, set SOLVER to a clean checkout of each revision, use the
same frozen directory and the profiling command above. The first
twelve lines of output give the reported operator measurements.
Run the derivative checks from each experimental checkout with

```sh
julia --compiled-modules=existing -O2 -t1 --startup-file=no --project=. \
  test/test_lresp_exact_second_order.jl
```
