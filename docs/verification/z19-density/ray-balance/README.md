# Infrared energy in the gas grid and ray history

The largest difference between the scalar IR energy density and
the angular integral through step 181 is **2.404 parts per million**
of the local scalar value. It occurs at step 141 in shell 53. The
[radiation ledger](../fallback/radiation_budget.csv) independently
places its largest relative radiation residual for that step in
the same shell and group. A discrepancy normalized to the total
radiation density can be small compared with the CMB and still
matter for changes above the CMB.

## Independent reconstruction

The [checkpoint audit](ray-zone53.csv) uses the step zero isotropic
energy density B = 6.67478120119589e−8 erg cm⁻³. For each impact
annulus intersecting a shell, integrate the volume outside a cylinder
of radius b inside a sphere of radius R. This volume is
4π/3 times (R² − b²)³ᐟ² for b < R and zero otherwise. Difference
the two spheres and two cylinders, then assign half that volume
to each direction. The script reads both words of each intensity
and of the scalar energy. It computes the weighted mean with 80
decimal digits to resolve cylinder differences across the grid.

The sign is scalar minus angular. Columns ending in B divide by the
bath energy density. The relative column divides by the local scalar
value. Peak locations use the largest magnitude in each normalization.
The [Julia reconstruction](angular181.csv) instead uses Titan's path
lengths and leading storage words. The peak absolute discrepancy
in bath units differs between the two methods by less than 1.1e−16
over the 182 checkpoints. The audit found no negative total directional
intensity. This test compares the two representations of stored energy.
It does not establish accuracy of the continuum source or flux.

## Refinement from the same step 140 checkpoint

Each experiment covers the same 884,516,398.27 seconds. Both words
of the endpoint clock must match. The one-step reference reproduces
the saved state exactly. The [substeps](substeps.csv) for four requested
bins include one Newton retry and seven accepted steps.

| Requested bins | Central T (K) | Signed imbalance (erg) | Shell 53 excess / B | Shell 53 gap / B |
|---:|---:|---:|---:|---:|
| Start | — | — | 0.002751737 | −1.82342e−7 |
| 1 | 680.266047 | −2.066e39 | 0.002917771 | −2.41080e−6 |
| 2 | 680.283738 | +1.357e38 | 0.002904876 | −1.77985e−7 |
| 4 | 680.283578 | +1.519e37 | 0.002904884 | −1.77985e−7 |

In the [refined endpoints](ray-ref141.csv), the shell 53 discrepancy
returns close to its initial size. The remaining peak is in the centre,
where the starting state already has a gap of 1.039e−6 B. The fine
calculation changes the shell 53 excess by about 0.44% relative to
one step. In terms of the increase since step 140, the difference
is about 8.4% of the fine result. [Escaping H₂ energy](resolution.csv)
changes by only 0.00142%. One interval cannot separate all effects of
timestep, nonlinear convergence and inherited discrepancies.

## Reproduce

Use the [181-step prefix](../sequence/README.md), Run 57 solver
900a318f, Julia 1.12.6 and the same single-thread settings. Set OUT
to a fresh directory, PIN to the prefix directory, RUN to Run 57
and TABLES to its original input data. From the verification checkout

```bash
set -eo pipefail
mkdir "$OUT"
f=docs/verification/z19-density/ray-balance
python3 -B test/test_cloud_ray_balance.py
python3 -B scripts/cloud_ray_balance.py "$RUN" "$PIN" --zone 53 | cmp - "$f/ray-zone53.csv"
j=(julia --startup-file=no --compiled-modules=existing -t1 --project="$SOLVER")
"${j[@]}" -O0 scripts/cloud_angular_storage.jl "$RUN" "$PIN/prefix.sha256" 181 | cmp - "$f/angular181.csv"
"${j[@]}" -O2 scripts/refine_cloud_step.jl "$TABLES" "$RUN" "$OUT/ref141" 141 1 2 4 --shells --momentum-face=53
cmp "$OUT/ref141/resolution.csv" "$f/resolution.csv"
python3 -B scripts/cloud_ray_balance.py "$RUN" "$PIN" --zone 53 --refine 141 --replay "$OUT/ref141" | cmp - "$f/ray-ref141.csv"
```

Elapsed time and cumulative allocations in the substep record may vary.
