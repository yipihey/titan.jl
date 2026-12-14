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
| [332](332/resolution.csv) | 1.33 × 10⁻³ | 3.31 × 10⁻⁴ | 4.48 × 10⁻⁴ | 2.74 × 10⁻⁴ |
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

## Timing and location of the first candidate surface

From the same step 331, all three [replays](332/surface.csv) end with
the candidate at face 17 (1.873 R☉), with a resolved jump at face 18.
The enclosed surface mass changes from 0.000802827 to 0.000802625
to 0.000802572 M☉. The slow core ends at face 10 on the original
step and face 9 in both refinements. Array indices in the file are
one higher than face numbers because the origin is face zero.

On the finest grid **in time**, the last negative flag occurs 18,234 s
after 331 and the first positive flag at 27,351 s. Central H₂ crosses
the atomic criterion of 0.25 between [these samples](332/convection.csv)
(0.26093 to 0.24701). At the latter time, the selected face is 18,
enclosing 0.001145 M☉. It moves inward by one face by the end of the
interval at 36,468 s. The flag therefore depends on when it is sampled.
The mass change across a moving diagnostic boundary is distinct from
accretion through a fixed sphere. This short test establishes neither
spatial convergence nor the lifetime of the core.

## A large central H₂ residual remains in the saved states

The [independent check](../../../../../test/check_refined_h2.py)
compares two calculations at the same substeps. Integrate the
central mass and H₂ continuity rows evaluated on the saved states
with their TR-BDF2 weights. Subtract the initial molecular fraction
times the mass residual, then divide by the final mass. Separately
subtract the transported, mixed and chemically produced fractions
from the actual change in abundance. Both calculations use Float64.
The reconstructed chemistry term agrees exactly between the two
evaluations at all 70 sampled stages.

| Reference | Full step discrepancy | Halves | Quarters | Actual change with quarters |
|---:|---:|---:|---:|---:|
| [280](280/gap.csv) | +1.02 × 10⁻¹⁰ | +5.47 × 10⁻¹² | +3.21 × 10⁻¹¹ | +7.34 × 10⁻⁵ |
| [288](288/gap.csv) | +4.19 × 10⁻¹⁰ | −1.33 × 10⁻¹⁰ | +6.72 × 10⁻¹¹ | −0.00438 |
| [332](332/gap.csv) | +0.00772 | +0.05998 | +0.01895 | −0.05446 |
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

## Where does the discrepancy first appear?

The [instrumented replays](newton.csv) of the five original steps
capture the residuals used in the final Newton acceptance decisions.
Each endpoint matches its original checkpoint. At each of two stages
per step all 100 H₂ rows, 100 HD rows and 600 radiation energy rows
agree exactly between Newton and the post-solve snapshot. The
[independent check](../../../../../test/check_cloud_newton.py)
also matches the central H₂ rows to the refinement archive and
reconstructs the continuum budget. Only the two central molecular
rows per stage and counts of differences over the grid are retained
here. The command below generates the full trace.

All 20 central species entries had weight one and were unmasked.
The acceptance norm divides the raw residual by a scale derived
from the largest weighted Jacobian entry in that row. At step 347
the first-stage H₂ residual is −2.996 × 10²⁴ g s⁻¹ with scale
1.823 × 10³⁸ g s⁻¹. Its norm contribution is 1.64 × 10⁻¹⁴.
Multiplying the same scale by the quadrature duration and dividing
by final central mass gives 9.39 × 10¹⁴. At 280 this factor was
only 241. A similar scaled residual at these two steps therefore
has very different implications for chemical accounting.

| Step | H₂ stage | Scaled residual magnitude | Signed contribution in fraction units |
|---:|---|---:|---:|
| 280 | TR | 4.65 × 10⁻¹⁴ | +1.12 × 10⁻¹¹ |
| 332 | TR | 2.08 × 10⁻¹⁵ | −0.02205 |
| 332 | BDF | 1.51 × 10⁻¹⁵ | +0.02977 |
| 347 | TR | 1.64 × 10⁻¹⁴ | −15.434 |
| 347 | BDF | 1.26 × 10⁻¹⁵ | −1.259 |

HD also has a large discrepancy at 347. Its two tracer contributions
are −8.096 and −1.791 in units of the **deuterium** fraction.
The norm checks a local correction scale. It cannot certify the
integrated tracer budget. The residual is present at acceptance,
before the zero-increment snapshot, HDF5 output or explorer export.

## Can the stored abundance resolve a small net rate?

The [scalar test](sensitivity.csv) varies only the central H₂ fraction
of a disposable stage copy. It recomputes the full continuity row with
the original history, gas and radiation fields. Starting at the stored
value, double the displacement in representable Float64 increments
until the row changes sign. Bisect in the same coordinates. Repeat
the original calculation after the search and require exact recovery.
This finds a local sign change. It assumes neither uniqueness nor
monotonicity in the presence of rounding.

The `shift` columns measure the displacement of the molecular fraction.
The remaining columns ending in `_x` are **row contributions** to
the integrated budget, multiplied by the TR-BDF2 weight and duration
and divided by the final central mass. They exclude the separate mass
residual. `down` and `up` probe one representable value on either side
of the stored abundance. `flo` and `fhi` are the two sides of the
bracket. At step 288 the largest bracket width in budget units is
2.35 × 10⁻¹¹. At 332 the two brackets span 0.0390 and 0.0400.
At 347 the first stage changes from −15.43 to −7.48 with a single
upward increment. Just 147 and 148 increments above the saved value,
the contributions are −0.0608 and +0.1345. The endpoint bracket spans
−0.0973 to +0.1443. The actual whole-step change is −0.000397.

Thus a tiny perturbation of the stored composition can have a large
effect on the reconstructed net rate. A raw row discrepancy of 16.7
cannot be read as an abundance error of 16.7. Tightening Newton
alone cannot place another Float64 value inside an adjacent pair.
These probes hold the other coordinates fixed and do not bound errors
of the coupled solution. A reformulation must test the net rates
and the integrated budget separately from state convergence.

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
let (lit,root,pin,out) = ARGS, steps = [280,288,332,345,347]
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
    347 "$R/347" 332 "$R/332" 345 "$R/345" 280 "$R/280" 288 "$R/288" --bracket
cmp "$R/rows/332-surface.csv" "$p/332/surface.csv"
for k in 280 288 332 345 347
do
  cmp "$R/rows/$k-bracket.csv" "$p/$k/bracket.csv"
  h5diff -q "$Z/ck/ck_000000$k.h5" "$R/$k/bins-1.h5"
  python3 -B scripts/refinement_cost.py "$Z" "$R/$k" > "$R/$k/cost.csv"
  python3 -B test/check_refined_radiation.py "$R/$k" "$d" | cmp - "$p/$k/checked.csv"
  python3 -B test/check_cloud_convection.py "$R/$k" --run "$Z" | cmp - "$p/$k/transport.csv"
  python3 -B test/check_refined_h2.py "$R/$k" "$R/rows/$k.csv" | cmp - "$p/$k/gap.csv"
done
python3 -B test/check_h2_resolution.py "$p" 280 288 332 345 347 | cmp - "$p/sensitivity.csv"
"${j[@]}" scripts/cloud_radiation_trace.jl "$TABLES" "$Z" "$d/prefix.sha256" "$R/trace" 1 347 345 332 288 280
for k in 280 288 332 345 347
do
  h5diff -q "$Z/ck/ck_000000$k.h5" "$R/trace/$k/bins-1.h5"
done
python3 -B test/check_cloud_newton.py "$R/trace" "$p" 280 288 332 345 347 | cmp - "$p/newton.csv"
```
