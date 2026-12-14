# Refining the same time interval before and after the surface flag

Each comparison uses a separate saved starting state. One full
step reproduced the complete managed checkpoint, including retries.
The finer replays reached both words of the same physical clock.
Temperature and density entries in each `resolution.csv` are maximum
absolute fractional differences over the mesh relative to the preceding
resolution. H₂ entries are absolute differences of the fraction.

| Reference | Temperature, full vs halves | Temperature, halves vs quarters | Density, halves vs quarters | H₂, halves vs quarters |
|---:|---:|---:|---:|---:|
| [280](280/resolution.csv) | 1.40 × 10⁻⁴ | 3.88 × 10⁻⁵ | 1.72 × 10⁻⁴ | 1.00 × 10⁻⁶ |
| [288](288/resolution.csv) | 1.10 × 10⁻⁴ | 2.82 × 10⁻⁵ | 2.54 × 10⁻⁴ | 9.27 × 10⁻⁶ |
| [345](345/resolution.csv) | 4.02 × 10⁻⁴ | 9.89 × 10⁻⁵ | 1.93 × 10⁻⁴ | 7.18 × 10⁻⁵ |
| [347](347/resolution.csv) | 1.32 × 10⁻⁴ | 3.32 × 10⁻⁵ | 7.22 × 10⁻⁵ | 2.54 × 10⁻⁵ |

The gross continuum residual sums magnitudes over cells, stages,
groups and substeps. Relative to total escaping H₂ energy it is below
3.1 × 10⁻¹² in both earlier intervals. At [345](345/checked.csv) it
decreases from 5.87% to 1.46% to 1.12%. At [347](347/checked.csv)
it changes from 3.40% to 2.84% to 2.88%. The finest run at 347
has 211 GMRES iterations versus 81 on the original, despite avoiding
the rejected proposal. Refinement alone has not demonstrated convergence
of the radiation budget.

## A large central H₂ residual remains in the saved states

The [independent check](../../../../../test/check_refined_h2.py)
compares two calculations at the same substeps. Integrate the
central mass and H₂ continuity rows evaluated on the saved states
with their TR-BDF2 weights. Subtract the initial molecular fraction
times the mass residual, then divide by the final mass. Separately
subtract the transported, mixed and chemically produced fractions
from the actual change in abundance. Both calculations use Float64.
The reconstructed chemistry term agrees exactly between the two
evaluations at all 56 sampled stages.

| Reference | Full step discrepancy | Halves | Quarters | Actual change with quarters |
|---:|---:|---:|---:|---:|
| [280](280/gap.csv) | +1.02 × 10⁻¹⁰ | +5.47 × 10⁻¹² | +3.21 × 10⁻¹¹ | +7.34 × 10⁻⁵ |
| [288](288/gap.csv) | +4.19 × 10⁻¹⁰ | −1.33 × 10⁻¹⁰ | +6.72 × 10⁻¹¹ | −0.00438 |
| [345](345/gap.csv) | +2.327 | +6.747 | −5.297 | +0.000404 |
| [347](347/gap.csv) | −16.693 | −3.678 | +0.753 | −0.000385 |

These discrepancies are in units of hydrogen fraction. A value
above one means the integrated terms are incompatible with the
saved fraction. No physical abundance exceeded one. At 347 the
inferred [chemical contribution](347/transport.csv) changes sign
under refinement. Central mixing is zero. The gross rate cancellation
and the weighted nonlinear stopping criterion both require scrutiny.
The [row replay](../../../../../scripts/cloud_refined_h2.jl)
uses zero increments on saved states. It does not preserve the
last Newton trial's internal arithmetic. No Float32 viewer values
enter this check. This unresolved failure precludes a quantitative
chemical interpretation of the hot core.

The [higher precision audit](precision/balance.csv) extends the
[earlier pair test](../chemistry/README.md) through 347. Keeping
the solver's Float64 input densities, log equilibrium constant and
collider factor fixed, replacing only the neutral pair by its 256-bit
value reverses the sign of the total at 336, 343 and 347. At 347
the original net is +3.470 × 10¹⁸ molecules cm⁻³ s⁻¹. The recomputed
net is −2.602 × 10¹⁷. Direct multiplication by exp(log K) reduces
the error in that pair from +3.730 × 10¹⁸ to −1.527 × 10¹⁶.
Other terms still use Float64. The test concerns an endpoint and
cannot apportion the integrated discrepancy between the stages.

## Reproduction

Use the [Run 60 environment](../README.md), G as the original solver
checkout and the [controller prefix](../controller/README.md) through 357.
The solver must be single threaded. The commands use an empty folder R
and store every intermediate stage. A TR state only supports diagnostics.

```bash
set -eo pipefail
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G")
p=docs/verification/z19-gravity-time/candidate/refinement
d="$OUT/through357"
"${j[@]}" scripts/cloud_hd_cycle.jl "$TABLES" "$Z" "$d/prefix.sha256" "$R/precision" 335 347 --rounding
python3 -B scripts/cloud_chemistry.py "$Z" 335 347 > "$R/precision/central.csv"
python3 -B test/check_hd_cycle.py "$R/precision/cycle.csv" "$R/precision/central.csv" 335 347
python3 -B test/check_h2_rounding.py "$R/precision" "$R/precision/central.csv" | cmp - "$p/precision/balance.csv"
python3 -B scripts/cloud_neutral_pool.py "$R/precision/cycle.csv" | cmp - "$p/precision/pool.csv"
"${j[@]}" -e '
include("scripts/refine_cloud_step.jl")
include("scripts/verified_cloud.jl")
let (lit,root,pin,out) = ARGS, steps = [280,288,345,347]
    inputs = sort!(unique(vcat(steps.-1,steps)))
    verify_cloud_inputs(root,pin,inputs)
    tables = replay_tables(lit,root)
    for k in steps
        refine_cloud_step(tables,root,joinpath(out,string(k)),k,[1,2,4];
                          radiation=true,convection=true,save_substeps=true)
    end
    verify_cloud_inputs(root,pin,inputs)
end' "$TABLES" "$Z" "$d/prefix.sha256" "$R"
"${j[@]}" scripts/cloud_refined_h2.jl "$TABLES" "$Z" "$d/prefix.sha256" "$R/rows" \
    347 "$R/347" 345 "$R/345" 280 "$R/280" 288 "$R/288"
for k in 280 288 345 347
do
  h5diff -q "$Z/ck/ck_000000$k.h5" "$R/$k/bins-1.h5"
  python3 -B scripts/refinement_cost.py "$Z" "$R/$k" > "$R/$k/cost.csv"
  python3 -B test/check_refined_radiation.py "$R/$k" "$d" | cmp - "$p/$k/checked.csv"
  python3 -B test/check_cloud_convection.py "$R/$k" --run "$Z" | cmp - "$p/$k/transport.csv"
  python3 -B test/check_refined_h2.py "$R/$k" "$R/rows/$k.csv" | cmp - "$p/$k/gap.csv"
done
```
