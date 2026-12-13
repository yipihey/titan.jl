# Time resolution during early contraction

The [first-law trial](../../README.md) crosses a peak density of
10⁻¹⁷ g cm⁻³ at step 202. The step lasts 1.3001663207390527e12 s,
or 1.96 free-fall times at the target density and 2.17 at the final
peak density. Pressure support can slow the evolution relative to
pressureless collapse. Check the actual change on shortening this step.

Each replay starts at the same accepted checkpoint 201. The original
uncapped step had to reproduce the entire saved state at 202 exactly
before attempting any subdivision. The comparison forces output at
equally spaced times, retaining the same solver, error controls,
line transfer and microphysics. A target can require more than one
accepted step. These are local replays. The ongoing cloud never
uses any of the refined states.

## Results

All four [runs](resolution.csv) ended at 130700392354333.5 s with
one accepted TR-BDF2 step per interval and zero rejections. The table
reports central temperature, the H₂ energy leaving the outer boundary
and the signed energy imbalance summed over the same physical interval.

| Intervals | T (K) | Escaped energy (erg) | Imbalance (erg) |
|---:|---:|---:|---:|
| 1 | 182.10993 | 5.1246393e45 | +1.9500e42 |
| 2 | 182.14787 | 5.1230211e45 | +4.7644e41 |
| 4 | 182.16595 | 5.1226183e45 | +1.1720e41 |
| 8 | 182.17023 | 5.1225183e45 | +2.8889e40 |

The differences in escaped energy fall by factors of 4.02 and 4.03.
The last change is −19.5 parts per million relative to the four-step
value. The imbalance falls by about a factor of four per halving.
These trends are consistent with second-order behaviour for these
integrals over this interval.

The [one to eight comparison](fields.csv) gives maximum fractional
changes across shells of 0.159% for density and 0.140% for temperature.
The [four to eight comparison](last.csv) gives 0.00855% and 0.0128%.
Turbulent speed changes more. The largest absolute change from one to
eight is 2.119 cm/s at checkpoint index 52, from 25.668 to 23.549 cm/s.
This is 1.19% of the original maximum speed and 8.26% of the local
speed. The largest change from four to eight is 0.319 cm/s at index
68. These face indices include the origin at index one.

The [central indicators](curvature.csv) for density and temperature in
the original step were 0.357 and 0.343, with a reported step estimate
of 0.551. These are internal error indicators. The [stage data](convection.csv)
show zero turbulent speed at the first interior face in both stages
of the original step. The refinement therefore gives little evidence
about heat transport in the later active centre. The results alone
do not justify a new free-fall timestep limit.

The [integrated tracer budget](transport.csv) weights both stages of
each step. With eight subdivisions, central x rises by 2.93720e−5.
Chemistry contributes 2.63608e−5, inflow contributes 3.01122e−6,
and turbulent mixing vanishes. The unresolved difference in x is
5.47e−17. All subdivisions give positive contributions from both
chemistry and advection. These integrals use the saved initial
abundance as the common reference for advective dilution.

The two, four and eight step [solver calls](substeps.csv) took 20.0,
33.2 and 63.9 seconds in total per trial. The original accepted step
used 16.52 seconds in the [ongoing history](../../adiabat/solver.csv).
Its exact replay repeated the 29 Newton iterations and 110 GMRES
iterations. The first replay was cold.

## Reproduction

Use the original first-law run as TRIAL and its unchanged line data
as TABLES. Use solver 341bbab in ADIABAT with Julia 1.12.6, one thread
including BLAS, Python 3.12 and h5dump. Use a fresh OUT directory.
HERE is this directory. Run the Julia command in the clean solver
checkout and the Python commands in the analysis checkout.

```sh
set -e
python3 -B scripts/cloud_prefix.py --at-least "$TRIAL" 202 "$HERE/../../adiabat"
(cd "$ADIABAT" && julia --startup-file=no --compiled-modules=existing -O2 -t1 --project=. \
  scripts/refine_cloud_step.jl "$TABLES" "$TRIAL" "$OUT" 202 1 2 4 8 --convection)
python3 -B scripts/refinement_cost.py "$TRIAL" "$OUT" > "$OUT/cost.csv"
python3 -B test/check_cloud_convection.py "$OUT" --run "$TRIAL" > "$OUT/transport.csv"
python3 -B scripts/cloud_curvature.py "$TRIAL" "$OUT" > "$OUT/curvature.csv"
python3 -B scripts/compare_cloud_states.py "$OUT/bins-1.h5" "$OUT/bins-8.h5" > "$OUT/fields.csv"
python3 -B scripts/compare_cloud_states.py "$OUT/bins-4.h5" "$OUT/bins-8.h5" > "$OUT/last.csv"
(cd "$OUT" && shasum -a 256 bins-*.h5) > "$OUT/bins.sha256"
```

The [digests](bins.sha256) identify these replay files. Compare the
physical fields separately from file metadata. The [cost audit](cost.csv)
checks the clocks, integrator, controller proposals and rejection counts.
The one-step timing includes compilation and the process was paused for
other checks. Exclude it from performance estimates. Allocation counts
are cumulative bytes allocated during the solver calls. They do not
measure peak memory.
