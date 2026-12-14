# Does rounding at density remove the asymmetric mass error?

The [gas storage trial](../gas-increments/README.md) produced a
negative integrated mass discrepancy at both Run 56 intervals and
all four timestep sizes. At small log density corrections d the
previous update multiplied by a rounded exp(d). The candidate
`51036e84` on `science-density-update` uses fma(ρ,expm1(d),ρ) within
a factor of two and the old expression otherwise. The same change
applies in trial residuals and accepted states. Temperature updates
and solver controls are unchanged.

## Coupled results

All 30 substeps matched both components of the control clock and
their durations. Neither solver rejected a step. These comparisons
start from the original Run 56 step 228 or 239. They are independent
numerical replays. They cannot test the entire collapse.

| Step | Parts | Previous mass gap (g) | Trial mass gap (g) | Previous imbalance (erg) | Trial imbalance (erg) |
|---|---:|---:|---:|---:|---:|
| 229 | 1 | −1.727e21 | +9.783e20 | +1.08601e39 | +1.08596e39 |
| 229 | 2 | −2.562e21 | +3.936e20 | +2.63438e38 | +2.63395e38 |
| 229 | 4 | −7.627e21 | −5.163e21 | +6.489e37 | +6.483e37 |
| 229 | 8 | −2.348e22 | +3.727e21 | +1.642e37 | +1.592e37 |
| 240 | 1 | −1.927e21 | +1.192e21 | +9.288e36 | +9.257e36 |
| 240 | 2 | −5.094e21 | −1.755e21 | +2.313e36 | +2.336e36 |
| 240 | 4 | −7.671e21 | +4.450e21 | +6.890e35 | +5.813e35 |
| 240 | 8 | −3.235e22 | −6.405e21 | +6.484e35 | +5.376e35 |

The [signed mass discrepancies](compare.csv) include net mass
transport through the outer boundary. Their magnitudes decrease in
all eight comparisons, with reductions of 84.1% and
80.2% on the two finest intervals. The energy imbalance decreases
in seven comparisons and increases by 0.98% at 240 with two parts.

At 240 with eight parts the [energy budget](refinement/balance/summary.csv)
shows +3.964e35 erg from gas rows and +1.434e35 erg from gravity.
The gas storage mismatch is +2.660e25 erg. The signed sum remains
0.00521% of the outward work. The absolute gas row sum decreases
from 8.529e35 to 6.935e35 erg. In 79 of the 80 outer samples the
two adjacent temperatures still give the same rounded product as
the accepted temperature. Improving density rounding does not resolve
the remaining thermal residual or prove temporal convergence.
At 229 with eight parts the negative gas contribution cancels part
of the positive gravity error. See the [individual terms](refinement/balance/terms.csv)
and [shell records](refinement/balance/shells.csv).

### Independent density probe

Apply the [same frozen-flux test](../gas-increments/README.md#density-rounding)
to the newly converged stages. In [these records](density/summary.csv),
current means the original direct exponential and shifted means the
candidate. Both columns are offline evaluations at the candidate's
states. Count rows with first = 1 once, leaving the outer subset for
separate analysis.

* Of 6,000 shell-stage pairs the number of accepted densities differing
  from the nearest Float64 solution of the frozen continuity equation
  falls from 1,014 to 54. The shifted formula reaches the nearest value
  on all candidate probes. The largest proposed |d| is 2.44e−16.
* The sum of weighted absolute local mass residuals over these separate
  experiments decreases from 1.297e23 to 1.134e23 g. At the eight-part
  240 interval, even solving the frozen equation to the nearest density
  leaves the same 3.083e22 g absolute residual. This is a local
  representability test holding fluxes and history fixed. It is not
  a conservation bound on a new coupled solve.

## Cost and reproducibility

Over [229](refinement/229/substeps.csv) and [240](refinement/240/substeps.csv),
both runs used 339 Newton iterations after compiling on the separate
free references. GMRES iterations changed from 1,282 to 1,307.
Summed timed solves took 451.0 and 456.6 seconds and allocated
6.89 and 7.23 GB cumulatively. These are single measurements with
other tests sharing the machine. They do not measure peak live memory.

Across eight matched endpoints the largest fractional temperature
and density changes were 3.76e−13 and 1.18e−14. Maximum absolute
face velocity change was 7.07e−9 cm/s. The [step 240 restart](restart.csv)
reproduced step 241 with fresh workspaces and matched all 133 radial
fields and 48 scalars of the explorer frame.

Use the [parent procedure](../gas-increments/README.md#repeat)
with GAS set to the density solver, OLD set to the gas storage
refinement folder and OUT set to a new directory. Set
`d="$s/density-update"` and use the following comparison command
in place of the previous one.

```sh
python3 -B test/compare_gas_increments.py "$s/gas-increments/refinement" "$r" \
  --states "$OLD" "$r" | cmp - "$d/compare.csv"
```

[Checkpoint digests](checkpoints.sha256) identify the separate
`density-update` replay directory. The 245 focused tests, solver,
gravity, residual identity, smoke and workflow checks passed. The
same three production derivative failures remain open as in the
control. See `docs/verification/density-update` in the solver checkout.
