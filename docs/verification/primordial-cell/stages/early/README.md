# Earlier cloud starts and six-group radiation exchange

**The direction of motion at a fixed mass remains sensitive to the starting
state.** At the final comparison time the run starting at 4,779 K gives
+67.2 m/s while the one starting at 7,652 K gives −21.9 m/s. Both use
16 parts per source interval. The earlier starts greatly reduce the first
molecular ion adjustment. They do not establish a physical bounce.

[Interactive replay and CSV export](results/motion.html) ·
[All substeps](results/history.csv) · [Simulation summaries](results/summary.csv)

The moving-shell and closed-cell experiments below answer different
questions. No data from the second experiment enter the first. Both
use the same 100-shell cloud sequence and the same finite ion kinetics.

## Motion through the hot interval

Use each checkpoint as a separate initial condition. Start with the
stored H, D and He species and zero H⁻ and H₂⁺ inventories as in the
[previous experiment](../dynamics/README.md). Thereafter carry all
twelve concentrations, pressure, gas energy, velocity and radius
continuously. The origin stays at zero and the external dark matter
halo remains fixed. The moving outer surface has the prescribed inward
velocity. The first step starting at 254 stores 2.66 × 10⁻⁸ of central
hydrogen nuclei in H₂⁺. At 260 the corresponding fraction is
1.11 × 10⁻⁵ for 16 parts. At 278 with four parts it is 0.121.
The earlier hot start at 292 reached 0.224 in just 36 seconds.

Sample the six prescribed radiation energy densities at the actual
trial radii, integrating piecewise constant source values in volume.
The previous experiment held the index fixed. Index matching would
assign the original radiation from outside the core to gas that
has already fallen deep inside it. The volume integral preserves
the energy inside the covered interval, including shells that span
several old cells. There is no extrapolation beyond the source grid.
Radiation affects the rates and atomic populations. Neither the
continuum nor the H₂ lines exchange energy or momentum directly with
these moving shells. Convection, mixing and nuclear burning are absent.

Use 3.3602668371598 × 10²⁷ g as the common mass. Its radius follows from
the shell density and its velocity is linear between the bounding
faces. The source markers use the same construction. The replay shows
all 25 shared source clocks from 279 through 303. The first cell in
each trajectory contains a different mass. The reported central
temperatures and first-face force terms refer to that cell.

| Start | Nominal parts | Accepted | Split | Final matched velocity (m/s) | Final central T (K) |
|---|---:|---:|---:|---:|---:|
| 254 | 16 | 791 | 7 | +67.16 | 58,172 |
| 260 | 4 | 174 | 2 | +9.90 | 54,434 |
| 260 | 8 | 345 | 1 | −13.94 | 54,125 |
| 260 | 16 | 690 | 2 | −21.91 | 54,027 |
| 278 | 4 | 103 | 3 | +113.08 | 60,839 |

The original source reaches +41.40 m/s. The differences between
starts include differences in mass resolution and the duration of
prescribed radiation. The [time refinement](results/refinement.csv)
from 260 shows the largest pressure difference shrinking from 13.87%
to 4.07% near shell 20 at step 277. The peak velocity difference
anywhere falls from 752 to 207 m/s. The final direction alone would
overstate confidence in the solution.

Initial trials stalled during a velocity derivative at 258, during
chemical solves near 268 and 288, and in momentum at 269 and 290.
For a failed chemical derivative probe use the opposite one-sided
difference. Reject a failed trial in the velocity search. On an
unresolved initial evaluation or exhausted solve, bisect the whole
interval and recompute both halves at their correct times. There is
no change to a stored state or residual target. Each rejected parent
has a record in the raw archive. The checker rebuilds the subdivision
tree, verifies both words of the forcing clock, and applies the
[work and momentum checks](../dynamics/README.md#discrete-balances-and-failures)
to every accepted step.

## How much LW accuracy is needed?

In a separate controlled test, hold volume and exterior shielding
columns fixed. Couple the twelve populations, gas temperature and six
radiation groups over one source step starting at 254, 260, 270, 278
and 292. Solve the local matter and radiation exchange with the native
opacities, atomic populations, HD and collision-induced absorption.
There is no spatial transport or H₂ line exchange in these cells. The
gas plus radiation equation cancels local exchange analytically. At
a hot-core sample, summing the separately rounded absorption and
emission terms would leave a residual up to 0.00156 of the hydrogen
thermal scale. The largest total storage residual among accepted
cells is below 1.36 × 10⁻¹⁴ on that scale.

| [Local comparison](results/exchange/comparison.csv) | Solved out of 500 | Failed with LW largest | Used extra LW allowance |
|---|---:|---:|---:|
| Direct Newton | 352 | 117 | 0 |
| Retry with log source and sink ratios | 439 | 60 | 0 |
| Retry plus 10⁻⁷ exposure budget | 473 | 23 | 99 |
| Retry plus 10⁻⁶ exposure budget | 478 | 20 | 104 |

The logarithmic retry changes the search direction for trace He²⁺
and radiation. Acceptance still checks the original dimensional
equations. For the last two experiments the only extra allowance is
on the LW energy equation. Write R for the signed residual in erg/cm³
integrated over the substep. Use the native unshielded forward rate
coefficient C per unit energy density and the full substep duration.
Keep the ordinary test unless **both** endpoint temperatures lie in
10–10,000 K and C Δt max(E_old, E_new) is within the exposure budget.
The extra allowance requires both

* |R| ≤ 64 ε n_H k_B T_old
* C Δt |R| ≤ exposure budget.

Here n_H counts hydrogen nuclei. For multiple equal substeps allocate
the budget in equal shares. The 10⁻⁶ choice comes from the existing
H₂ coupling tolerance. The tighter comparison checks sensitivity.
The first inequality limits the local energy imbalance to the material
solver's roundoff scale. The second treats the residual as an energy
density perturbation persisting for the whole substep. This is a
sensitivity estimate. It cannot bound the propagation of radiation
errors into other shells or later steps.

Both budgets retain every one of the 439 strict solutions. The
maximum relative temperature difference on these common cells is
3.88 × 10⁻¹¹ or less and the maximum absolute difference in the
fraction of H nuclei in H₂ is 2.23 × 10⁻¹⁶ or less. The extra
allowance was needed in 104 cases at 10⁻⁶. Their largest integrated
LW residual corresponds to an unshielded exposure of 6.40 × 10⁻¹⁵
or less. On the [473 cells common to both budgets](results/exchange/sensitivity.csv)
the largest absolute temperature difference is below 9.10 × 10⁻¹³ K
and the stored H₂ fractions are identical. The other five successes
at 10⁻⁶ lack this tighter comparison.

Twenty of the 22 remaining failures have their largest
defect in LW, one in He²⁺ and one in H₂. A failed cell has no accepted
state. Successful cells without a strict solution lack that comparison.

The [coupled cloud test](../../../lw-predictor/stage/lines/span/control/README.md)
supports relaxing only an intermediate prediction under its additional
guards. Full transport, illumination changes and accumulated dose
still need verification before extending this local test to the
production controller. These cell counts do not measure a speedup.

## Reproduction

Use the verification checkout, Julia 1.12.6 and solver checkout IV
at `500829e2383f0173d41df078eec6ed0f3ffc8415`. TABLES is the same
H₂ and CIA root as [Run 69](../../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/turn/mass/transport/coupled/README.md).
The first command checks the [archive](archive.sha256) and regenerates
all analysis and the offline replay. The second also rebuilds the raw
records and runs the solver tests. Use fresh output directories. The
browser check needs Node and Playwright with Chromium.

```bash
bash test/verify_ion_early.sh "$OUT/check"
bash test/verify_ion_early.sh "$OUT/fresh" "$IV" "$TABLES"
node test/ion_early.cjs "$OUT/check/results"
```

The forcing comes from the adaptive branch originating at 200.
Use early254 through step 254, early260 through 260, early264 through
264, early280 through 280, early292 through 291 and the original
reference in Run 69 thereafter. Read the native checkpoints from the
corresponding leg directories. The checkpoint reader verifies the
contract and digest. The two-word clock check rejects a gap or
inconsistent parent duration.

Each process used one thread including BLAS. Wall times including
compilation and output were 412, 156, 191, 290 and 102 seconds in the
order of the motion table. Peak RSS was below 1.55 GB per process.
The radiation scans used up to 1.91 GB each. Some trials overlapped
on a shared machine. Tables use cgs units unless explicitly labeled.
