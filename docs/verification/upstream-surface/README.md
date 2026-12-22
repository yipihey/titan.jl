# Eulerian ABN02 solver audit

This review uses the merged source at `7c1b7424` and the external 300-shell
Eulerian experiment. The exact sequence of executable revisions for that run
is unknown. Treat its history as observational evidence and the checkpoint
replays as separate numerical experiments. Neither certifies an uninterrupted
low-density z = 19 calculation.

## What costs time

[The grouped history](cost.csv) uses the first 3,870 accepted steps. For
example, step 2709 advanced 5,541.354 s in 6.581 wall seconds with eight
Newton iterations and no retries. A single inexpensive step misses the cost
of occasional rejected proposals.

| Steps | Wall hours | Steps with nonlinear retries only | Share of wall time | Share of physical advance |
| --- | ---: | ---: | ---: | ---: |
| 1–2700 | 12.06 | 239 | 37.1% | 4.8% |
| 2701–3300 | 4.26 | 92 | 54.7% | 12.3% |
| 3301–3870 | 8.96 | 121 | 68.3% | 17.9% |

The last interval had 175 nonlinear rejections and zero error-estimator
rejections. Median wall cost was 161.1 s on steps with retries and 18.86 s
on the 449 clean steps. Median reported Newton counts were 10 and 8.
The timer surrounds the entire call to `advance_step!`, including the
eventual success. The Newton counter covers the accepted attempt and can
include an internal second-stage retry. The nonlinear reject counter can
also include equation-of-state failures. These columns cannot establish
how many seconds a solver change would save. Compare equal physical
intervals with the same starting state and count work in every attempt.

## Which physics ran

- The reviewed driver loads the red ABN02 profiles and a static halo from
  `dm_z19_r`. It constructs a fixed outer inflow and a 54.5 K radiation
  boundary. It can rebuild configuration and conditionally modify state on
  restart. The presence of those branches does not identify which ran.
- Saved steps 0, 2710 and 3870 have primordial coupled kinetics, multigroup
  primordial opacity, balanced isotope flux, TOV 1PN gravity and
  `compatible_gravity_work = false`. Audit signed work and the gravity
  discrepancy over equal times as in the [late review](../late/README.md).
- All three have `include_h2_ali = true`, zero H₂ levels and empty line
  and CIA table identifiers. The driver passes no line solver. The
  [residual](../../../src/hydro/ResidualAssembly.jl) selects analytic H₂
  cooling in this mode. This history cannot validate line escape, the
  allocation of line energy versus continuum IR, or binary CIA tables.
- At step 3870 the central temperature is 466,774 K and the peak is
  11,011,863 K. Inspect the enclosed mass, compression, energy sources and
  spatial convergence of the off-centre maximum before interpreting it.

## Does low shell mass hide fast dynamics?

The controller estimates curvature using the start, TR and BDF states.
The original surface policy checks speed inside its column-defined edge.
Outside, a neutral six-shell region and a low-column cavity also receive
mass reductions. Neither outer branch checked speed. The proposed change
applies the same existing speed test to all three regions. It uses both
bounding faces at both stages and the final gas sound speed. This change
adds no parameters. The inherited 0.35 Mach threshold still needs a
refinement study, as do the separate ionization and radiation weights.

[Paired tests](paired.csv) compare 100 shell probes at ten fixed
checkpoints. Each sets the midpoint density in one shell 0.01% above its
saved value and holds all other values fixed. The only nonzero curvature
is then the density term. In 44 probes the weight rose from 0.02 to 1.
All 44 were at Mach 12.81–23.62. The other 56 weights were unchanged.
This establishes a factor of 50 in sensitivity for those probes. Actual
step acceptance depends on which component dominates the full estimate.

## Reproduction

Use a local copy of the original performance CSV and checkpoint directory.
The original data are external. The paired CSV includes SHA-256 identifiers
for the input checkpoints. The SHA-256 of the performance CSV through
step 3870, including its header and newline, is
`51c30f5eb8e5ed4a4648c5927f7e10e6e27e1285312f10e7a05aaa5fe988dd33`.
The driver inspected was `run_eulerian_collapse_explorer_nz300.jl` with
SHA-256 `3afc026add368b00af5886cf5781c42362b9b5a0ae574b0c44014722ea46a8bd`.

Run in the audit checkout. Set `RUN` to the directory containing `ck/`,
`PERF` to the history and `OUT` to a fresh results directory. For the
upstream comparison run the weight probe again with `--project` pointing
at a separate instantiated checkout of `7c1b7424` and a different output
name. Pair rows by checkpoint digest and shell index. Only the weight
column may differ. The step replay loads the reference error estimator
from the pinned Git object and needs local history.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 test/test_audit_step_cost.py
python3 scripts/audit_step_cost.py "$PERF" "$OUT/cost.csv" 2700 3300 3870
julia --project=. --startup-file=no -t1 test/test_surface_weights.jl
julia --project=. --startup-file=no -t1 -O0 test/audit_surface_weights.jl \
  "$OUT/weights.csv" "$RUN"/ck/ck_000{2700,3000,3200,3300,3400,3500,3600,3700,3800,3870}.h5
julia --project=. --startup-file=no --compiled-modules=existing -t1 -O1 \
  test/audit_surface_step.jl "$RUN" 3870 2
```
