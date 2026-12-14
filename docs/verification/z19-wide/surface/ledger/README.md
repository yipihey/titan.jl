# Localizing the signed energy error in Run 56

These [four intervals](balance.csv) use the original solver
`6bb989bc`. Each interval starts at the preceding checkpoint.
The saved intermediate state is from a replay whose full endpoint
agrees exactly with the archive. The [row reconstruction](../../../../../scripts/cloud_ledger_rows.jl)
uses the original nonlinear stage history and dt. The
[independent sums](../../../../../scripts/cloud_ledger_balance.py)
cross-check both the signed and absolute continuum energy residuals
and the central IR row against [production records](../radiation_budget.csv).
All contributions are signed in erg. Positive imbalance means the
sum of stored energy change and outward work exceeds the net sources.

## Partition

Add the following seven terms and the reported remainder to reproduce
the [total imbalance](../conservation.csv). All integrated rates use
the physical TR-BDF2 weights (1+B)γ Δt and c₂ Δt.

* **Radiation** sums the energy rows, with sign, over shell, group
  and integration stage. **Rad_store** is the actual change in
  continuum energy minus storage represented by these rows. The
  ledger differences wide products, while the rows evaluate products
  and extrapolated history in Float64.
* **Gas** sums the gas energy rows. Remove the continuum contribution
  where the solver combines gas and radiation into one thermal row.
  The diagnostic reconstructs gas terms without explicit H₂ line
  losses and then adds the archived integrated held loss exactly once.
  **Gas_store** compares the ledger change in gas internal energy
  with the stage storage terms.
* **Momentum** integrates each interior momentum residual times
  its stage velocity. Prescribed boundary velocities are excluded.
* **Gravity** is the ledger change in gravitational potential energy
  plus boundary potential energy transport minus the integrated
  interior mass flux times the discrete potential jump. Compatible
  gravity work combines the gravitational force in the momentum
  equation and the gas internal energy correction to give this
  interior power. The [component file](parts.csv) retains both
  contributions to the comparison.
* **Line** is escaping minus held H₂ line energy. It is separate
  from the continuum and from the gas term above.

The remainder can include mass and kinetic terms, boundary arithmetic,
turbulent exchange and rounding. It is a measured residual of this
partition. It is not assigned to a physical cooling process.

## Independent tests

On the fixed grid, potential energy U is a bilinear self term Q
plus the linear external halo term. Let a, s and b denote the initial,
TR endpoint and final states. The midpoint derivative is exact for
this quadratic. Expanding U(s) and U(a) about b in the BDF stage gives
the temporal contribution B Q(a−b) − (1+B) Q(s−b). Evaluate Q on
differences of densities and enclosed masses before summation. The
other gravity contribution includes differences between mass history
and integrated flux. Do not add these two terms to the balance again.

The [cell table](cells.csv) records the change in stored E times V,
the integrated stage residuals and storage terms, and the energy
spacing V times the next Float64 increment at the final E. The signed
sum over IR cells with identical endpoint E is frozen_ir. A zero
endpoint change need not imply a zero intermediate change.

For group 1 also difference the angular histories along every half
chord, including both rounding tails, before integrating in projected
area and length. On this grid the constant incident bath cancels.
Adding angular_delta to the imbalance tests what replacing just the
IR storage term in the ledger would imply. No solution is changed.
This comparison by itself cannot establish which flux is accurate.

## Findings

| Step | Archived imbalance (erg) | With angular storage (erg) | Gravity (erg) | Temporal part of gravity (erg) |
|---:|---:|---:|---:|---:|
| 229 | +6.234e38 | +1.0754e39 | +1.07543e39 | +1.07543e39 |
| 240 | −1.442e38 | −4.753e36 | −4.807e36 | −4.808e36 |
| 244 | −8.812e37 | −1.379e36 | −1.406e36 | −1.406e36 |
| 251 | −4.541e37 | +4.692e34 | +4.466e34 | +4.470e34 |

At 240 the continuum rows sum to −1.365e38 erg. Five IR shells
with unchanged scalar endpoint energy contribute −1.059e38 erg.
In shell 96 the row contributes −2.442e37 erg and a single Float64
increment is 2.596e37 erg after volume weighting. The gas can evolve
while a small radiation change against the background is lost in
the scalar representation. The separate difference between the
continuum ledger and stage storage is −2.926e36 erg. Across these
four steps the absolute partition remainder never exceeds 8.41e31
erg and the held versus escaping line difference stays below 8.67e33
erg. This last check only compares integrated line powers.

For each IR shell also hold the stage fluxes and sources fixed.
The required energy increment then equals the sum of the two
integrated storage terms minus the two integrated residuals.
Subtract this from the angular change. The signed sum is
angular_row_gap and the sum of magnitudes is angular_row_abs.
The latter stays below 7.63e32 erg in all four intervals, so the
agreement extends to individual shells. This comparison uses the
computed rates without readjusting the coupled gas state.

Of 19 unchanged IR cells across the four intervals, five required
more than half a spacing, including shell 95 at 244 with 1.352
spacings. Rounding the final value once cannot explain all the
missing energy. Intermediate arithmetic and nonlinear convergence
also need checking. The counts use the local upward Float64 spacing
at the final energy density.

The [rounding experiment](frozen.csv) uses exact fractions of the
recorded binary values, with the fluxes and sources held fixed.
All 19 cells also had zero storage in each stage row. Let A and D
be the negatives of the integrated TR and BDF residuals divided by
volume. Compare rounding E + A + D once with rounding
S = E + A/(1+B) and then S + B(S−E) + D. All reported changes
are in local Float64 spacings. Separate rounding leaves 17 cells
unchanged, including three of the five above half a spacing. For
shell 96 at 240 it predicts a gain of one spacing and for shell 95
at 244 it predicts two. The original solver records zero in both.
This experiment isolates rounding at stage endpoints. It does not
simulate nonlinear iterations or products with the volume.

## Why the other two cells did not move

The [iteration trace](updates.csv) contains all 12 Newton updates per
shell for shells 95 and 96 at steps 240 and 244. Both full endpoint
states reproduced exactly. Each stage had two line iterations. The
Newton counter restarts at one on each solve. Raw is the linearized
relative step in units E/ulp(E), mapped is the positivity coordinate
after damping in the same units, and actual is the change in E divided
by ulp(E). Scale and weight convert the unscaled energy residual in
erg/s to the solver's dimensionless merit component.

* At 240 in shell 96 the TR linearized update is +0.551 spacings.
  The inverse positivity map first forms 1 + δ. For this E, half a
  spacing at unity corresponds to 0.560 spacings at E. The sum rounds
  to one and the mapped update vanishes. All six TR updates and all
  six smaller BDF updates leave E unchanged.
* At 244 in shell 95 the TR linearized update starts at +0.792
  spacings. E increases by one spacing. The rounded product E V
  increases by 1.778 times V ulp(E). The next proposal is −0.986
  spacings. The six accepted TR changes alternate +1 and −1. The
  BDF proposals of +0.396 spacings map to zero. At both shells these
  updates are unmasked and undamped. The scaled residuals on these
  rows are already near machine precision.

The [trace driver](../../../../../scripts/cloud_trace_newton.jl)
checks a digest of the original Newton source and inserts a read-only
observer in the ordinary accepted line search in a standalone Julia
process. The [independent check](../../../../../test/check_newton_updates.py)
requires the full iteration counts and reconstructs the actual changes.
The driver does not edit solver files. The two cases motivate keeping
small increments through the variable transformation, differencing
before volume weighting on a fixed grid, and carrying the low part
through stage history. Tightening the global tolerance cannot make
an unrepresentable update survive.

## Extension through the archive

The [endpoint test](ray-storage.csv) covers every accepted step from
229 through 365. For each shell subtract V ΔE₁ from the integrated
angular change. Columns delta and gross give the sum and sum of
absolute values over shells, peak is the shell of largest magnitude,
peak_delta retains its sign, and frozen sums the angular changes where
ΔE₁ = 0. The cumulative columns use a direct difference to step 228.
All energies are in erg and dt is in seconds.

The [two windows](windows.csv) distinguish cancellation between steps
from improvement in individual steps. In 229–255, 24 of 27 absolute
errors decrease but the signed sum changes from −1.105e39 to
+2.035e39 erg. In particular the two errors partly cancel at 229.
In 256–365 all 110 absolute errors decrease. Their sum drops from
6.545e39 to 3.279e38 erg (1.215% to 0.061% of integrated outward
work). The signed sum changes from −6.545e39 to +3.233e37 erg.
Shells with unchanged E₁ account for 5.929e39 of the 6.578e39 erg
storage difference in this window.

The test changes only how the energy is counted offline. A solver
change needs consistent small increments in the radiation equation,
stage history, restart state and energy ledger. The gravity contribution
has its own [timestep convergence test](refinement/README.md). The [weighted streaming
trial](../weighted/README.md) addresses angular consistency separately.

## Repeat

Start after the [surface replay](../README.md#repeat) with the same
shell variables, original solver and saved intermediate stages.

```sh
l="$s/ledger"
run_audit scripts/cloud_ledger_rows.jl "$TABLES" "$RUN" "$p/prefix.sha256" \
  "$tmp/stages" "$tmp/energy" 229 240 244 251
for f in parts cells
do
  cmp "$tmp/energy/$f.csv" "$l/$f.csv"
done
python3 -B scripts/cloud_ledger_balance.py "$tmp/energy" "$s" | cmp - "$l/balance.csv"
python3 -B scripts/cloud_frozen_storage.py "$tmp/energy" | cmp - "$l/frozen.csv"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/cloud_trace_newton.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$tmp/trace"
cmp "$tmp/trace/updates.csv" "$l/updates.csv"
python3 -B test/check_newton_updates.py "$l"
python3 -B scripts/cloud_prefix.py "$RUN" 365 "$tmp/all" --extend
cat "$p/prefix.sha256" "$s/stop/prefix.sha256" | cmp - "$tmp/all/prefix.sha256"
run_audit scripts/cloud_ray_storage.jl "$RUN" "$tmp/all/prefix.sha256" \
  "$tmp/ray-storage.csv" 229 365
cmp "$tmp/ray-storage.csv" "$l/ray-storage.csv"
python3 -B test/check_ray_storage.py "$l" | cmp - "$l/windows.csv"
python3 -B -m unittest test/test_cloud_ledger_balance.py
```
