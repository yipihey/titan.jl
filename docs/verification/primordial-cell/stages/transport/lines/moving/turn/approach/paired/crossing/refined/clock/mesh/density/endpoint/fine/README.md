# What limits the solve on the 145-shell grid?

The [local energy balance](../../../work/README.md) tests whether
the differences in neighboring shells cancel and traces the work
transferred across their shared face.

The 145-shell minmod run reached **280,078.94998916204 s** after
Run 69 checkpoint 260 without rejecting a step. All four grids have
the same final time with zero low word. The Lyman–Werner (LW) group
never failed alone. In the sampled line searches even the apparent
LW slowdowns trace to the logarithmic helium balance. The largest
uncertainty exposed here is the spatial resolution of the compression
front.

[Step and error summary](results/summary.csv) ·
[Leading equations](results/ranking.csv) ·
[Original mass intervals](results/bracket.csv) ·
[Integrated heat and direct LW losses](results/heating.csv)

## How often could a looser LW test end an iteration?

| Shells and initialization | Steps | Newton corrections | LW largest | LW alone | Group 2 led final correction |
|---|---:|---:|---:|---:|---:|
| 100 original | 256 | 1,804 | 407 | 0 | 257/257 |
| 115 flat | 315 | 2,118 | 435 | 0 | 316/316 |
| 115 minmod | 322 | 2,160 | 437 | 0 | 323/323 |
| 145 minmod | 426 | 2,738 | 539 | 0 | 426/427 |

Count corrections within accepted steps and the last correction
in each line pass that took at least one. The [115-shell study](../README.md)
includes the one rejected initial flat trial separately. Keep the
100-shell reference only once when comparing to earlier work.

Of 8,820 corrections, LW had the largest physical residual before
1,818. Another equation exceeded 10⁻⁸ in every case. The only last
correction led by LW was in step 43 of the 145-shell run. Its residual
was 1.352 × 10⁻⁸ in shell 58 while the largest other material or
transport residual was still 1.015 × 10⁻⁸. The remaining 1,322 final
corrections were led by group 2 (0.7551–11.2 eV).
Loosening only the LW residual threshold would save no corrections
on these recorded paths. This does not bound its effect on the
Jacobian or on the evolution of a cloud with a stellar source.

If LW does become the sole obstacle, the experimental
`IonTransport.weak_lw` test offers a local alternative to a fixed
relaxation. For a proposed relative allowance, multiply it by the
larger of the old and new unshielded dissociation exposures over
the step. Require that estimate to stay within the normal tolerance.
Also charge the integrated residual against both the local thermal
scale and the unshielded exposure for a full step. Require both
temperatures to be in the shielding range and every other equation
to pass. This test does not bound errors transported into other cells,
or accumulated over many steps. It is off in these comparisons.
The [bright pulse](../../../../reuse/README.md) shows why a weak
initial field alone is insufficient grounds to skip a group.

The largest measured change in the 145-shell run was pressure in 222
steps and mechanical work in 204. These labels describe the accepted
step, after the mechanical predictor and any clipping at the target.
Maximum normalized gas energy and group errors were below 4.57 × 10⁻⁹
and 9.97 × 10⁻⁹. The whole-cloud energy defect in a single step stayed
below 1.51 × 10⁻¹³ of the initial thermal scale. Use the
[guarded matrix reuse test](../../../../reuse/README.md) for an
alternative that retains every residual check.

## What happens in original shell 22?

[Differences at the same time](results/comparison.csv) ·
[Crossing the fine endpoint density](at-density.csv) ·
[Crossing each coarser endpoint density](reverse.csv)

This mass interval ends at 7.15704 × 10³⁰ g. It has the largest
difference in all six quantities in the minmod comparison. At the
shared endpoint the 115-shell result has 43.0% less pressure and
19.1% less density than the 145-shell result. The respective
temperatures are 13,319 and 17,552 K, and the fractions of H nuclei
in H₂ are 0.12098 and 0.09796. The outer-face velocities are −15.10
and −19.97 km/s (positive outward). No child lost as much as
5.44 × 10⁻⁸ in cumulative direct LW dissociation. This gross channel
is too small to explain the H₂ difference. Gas heating and other
radiation feedback remain coupled.

The 115-shell run has no upward crossing of the 145-shell final mean
density in that interval. Reverse the question and look for a unique
upward crossing of the 115-shell final density on the finer grid.
The two samples around 1.54201 × 10⁻⁴ g/cm³ are fine steps 415 and
416, taken 4,037 and 3,677 s before the endpoint. They differ in
density from the coarser value by −0.139% and +1.754%.

| Fine minus 115-shell endpoint | Step 415 | Step 416 |
|---|---:|---:|
| Pressure relative to 115-shell value | +29.37% | +32.84% |
| Temperature (K) | +2,798 | +2,915 |
| H₂ fraction | −0.000246 | −0.002772 |
| Face velocity (km/s) | −6.168 | −6.081 |
| Accumulated viscous heating (erg/g) | +5.04 × 10¹¹ | +5.24 × 10¹¹ |

The smaller H₂ discrepancy is consistent with a difference in
compression timing. The remaining differences in pressure, velocity
and viscous work require further resolution tests. Mean density alone
does not identify the full thermodynamic state or the distribution
of mass inside an original cell. Neither sample is interpolated.
The crossing tables give differences relative to their named
reference for density and pressure, absolute signed differences
in cgs for other quantities, and reference time minus crossing
sample time in seconds. The case column identifies the coarser
grid in both tables. A missing or ambiguous crossing has no values.

This is a moving finite-inventory component replay. As in the
[time study](../../../../README.md), it has no production convection
or turbulence, and starts the two molecular ions at zero. The
calculations do not establish convergence or the collapse history
through stellar evolution.

## Why does Newton shorten an update when LW leads?

[All first-pass proposals](search.csv) ·
[Offline helium trial](helium.csv) ·
[Illumination test](../../../../reuse/README.md)

The largest physical residual and the reason for rejecting a proposal
can differ. Replay 19 first line passes. Use steps 1, 42, 100 and 123
of the 100-shell 0.20 control and its separate initial LW flash,
steps 1, 2, 39, 154, 277, 278, 280 and 322 of the 115-shell minmod
run and steps 1, 2, 42, 43, 187 and 370 of the 145-shell minmod run.
These include early and late samples, the original bracket tests and
examples where LW leads repeatedly. The selection deliberately
emphasizes difficult steps. It cannot estimate a population frequency.

Start each step with the stored gas, radiation, velocity and line
power, or reconstruct the first state. Hold the line power fixed for
this pass. The diagnostic uses fresh Newton matrices. It checks the
recorded score, merit, force, largest non-LW residual, location, inner
velocity and temperature at every accepted iterate, including the
terminal one. It also evaluates the proposed updates the solver
discarded. The columns `lw` and `rest` are the maximum normalized LW
residual and the maximum remaining contribution to the line search
respectively. The latter includes the logarithmic He²⁺ balance. Their
maximum is the merit. The physical row score used for convergence
can differ from that merit.

Of 163 proposals, 153 were accepted. In all 10 rejected proposals,
the He²⁺ log balance alone exceeded the previous merit. Eight began
with LW as the largest physical residual. For example, on step 370
the full proposal cut LW from 0.882 to 0.0368 but increased the other
maximum from 0.0752 to 1.070 in shell 57. The solver halved the update.
Simply dropping LW from the merit would also change accepted steps.
In 13 accepted proposals the other maximum did not decrease while LW
initially dominated the merit.

### A trial that helps late in the sample but hurts at startup

For every first pass with a rejected proposal, repeat the solve from
its initial state. If a full update fails the descent test, try a local
correction for any He²⁺ log imbalance at least as large as the previous
merit. With nonnegative history and production and loss coefficients
held fixed, multiply the trial He²⁺ density by the ratio of the source
side of its equation to the sink side including storage. This exactly
balances that frozen scalar equation in real arithmetic. Recompute the
complete coupled residual with updated coefficients. Keep the usual
descent, element inventory and 10⁻⁸ residual tests. If the proposal is
invalid or fails, go back to halving the original correction.

| First passes | Ordinary Newton corrections | Revised | Extra residual evaluations for helium |
|---|---:|---:|---:|
| Step 1 on both grids | 18 | 22 | 2 |
| 115 shells, steps 277, 278 and 280 | 24 | 18 | 6 |
| 145 shells, step 370 | 7 | 6 | 2 |

The additional evaluations replace trial evaluations for the half
steps. The largest final differences were under 7.14 × 10⁻¹¹ K,
5.63 × 10⁻¹⁴ in relative pressure, 3.84 × 10⁻¹⁴ in H₂ fraction,
3.32 × 10⁻⁹ cm/s in velocity and 1.54 × 10⁻⁸ in relative radiation
group energy. Both solvers met their residual tests. These differences
are between two solutions of the first line pass only. Neither the
remaining line feedback nor subsequent steps use this alternative.
The mixed iteration counts and additional residual work give no
basis for a production change or a whole-run timing claim.

## Reproduction

Use the [mesh environment and launch commands](../../../README.md)
with the minmod driver, four parts, 0.1 change limit and the original
target above. The 36.97 MB suffix contains steps 188–426 with all
checkpoints and diagnostics (132.64 MB before compression). All
earlier steps matched the [200,000 s archive](../../README.md)
byte for byte before packaging. The full process peaked at 1.90 GB
resident, used 5,708 user CPU seconds and spanned 5,799 s between
log creation and the final write, including pauses for verification.
The operating system elapsed counter of 445 s conflicts with the
single-thread CPU time and log timestamps.

The first command reconstructs all four histories and the two
density comparisons. The second also replays the first-pass searches
and helium trials with the guarded solver tree at `f67d231b` and no
factorization reuse. Supply a repository with that commit as
`SOLVER_REPO`. Use new output directories.

```sh
bash test/verify_ion_mesh_fine.sh "$OUT/check"
bash test/verify_ion_mesh_fine.sh "$OUT/cold" "$SOLVER_REPO" "$TABLES"
bin/titan explore --cloud-mesh "$OUT/check/view"
```

In the explorer select original shell 22 at the final time to inspect
the native cells. The density panel uses the fine reference. Use
`reverse.csv` for the reverse comparison. With Playwright and the
server base URL including the trailing slash, run

```sh
node test/ion_phase_view.cjs "$URL" "$OUT/check/at-density.csv" "$ENDPOINT/arrival/channels/children.csv"
```

Set `ENDPOINT` to the parent of this directory for the optional
third argument, the [archived child table](../arrival/channels/children.csv).
The small table on screen rounds scientific notation to two significant
digits. CSV retains the individual time words. The browser test checks
the rounded labels and the full numerical export separately.
