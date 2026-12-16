# Where did the extra energy in shell 22 come from?

The [inner velocity trace](wave/README.md) follows the 205-shell run
through the brief reversal of the first six moving faces. It tests
for direct central viscous heating and defines a graded comparison.

At [the shared endpoint](../density/endpoint/fine/README.md) the
145-shell calculation gained 47.61% more gas energy per gram in
original shell 22 than the corresponding 115-shell calculation.
In adjacent shell 21 it gained 16.24% less. Across both shells
the difference shrinks to **3.152%**. Pressure work, viscous heating
and kinetic energy still differ even over wider intervals. The
agreement in the average conceals errors in the radial structure.

[Work at both final samples](energy/parents.csv) ·
[Steps for shells 21–22](energy/history.csv) ·
[Conservation check](energy/summary.csv) ·
[Viscous deposition by mass](deposition.csv)

## Same time, same material

Compare the two minmod grids 280,078.94998916204 s after Run 69
checkpoint 260. For each original mass interval sum the increments
since initialization with the actual child masses as weights. In
the table, subtract the 115-shell result from the 145-shell result.
Units are 10¹² erg/g except in the last column, which divides by
the magnitude of the 115-shell change in gas energy.

| Original shells | Gas energy change | Pressure work | Viscous heat | Kinetic energy change | Relative gas difference |
|---|---:|---:|---:|---:|---:|
| 21 | −1.1980 | −0.0258 | −1.1722 | +0.0029 | −16.24% |
| 22 | +1.3322 | +0.6155 | +0.7167 | +0.0892 | +47.61% |
| 21–22 | +0.1554 | +0.3172 | −0.1619 | +0.0490 | +3.152% |
| 20–23 | +0.0266 | +0.1325 | −0.1059 | +0.0929 | +0.728% |
| 11–25 | −0.0225 | +0.0246 | −0.0471 | +0.0364 | −0.651% |

The pair of shells encloses 2.50774 × 10³⁰ g of material between
4.64930 and 7.15704 × 10³⁰ g. The individual changes in energy
gain are −1.397 × 10⁴² and +1.787 × 10⁴² erg. About 78% of the
excess in shell 22 cancels against the deficit in 21. The work
across the **shared boundary** at 5.81570 × 10³⁰ g helps account
for that pattern. The finer solution transfers 1.724 × 10⁴² erg
less inward across this boundary by pressure and stress together.
The flux through a shared face cancels exactly in the combined
balance before rounding. Gravity and the other faces also contribute.

Inside shell 22 the finer solution gains an additional
4.343 × 10¹¹ erg/g from gravity. Its difference in cumulative
continuum heating is −2.32 × 10⁶ erg/g. The difference in signed H₂
line heating is about +4.16 erg/g. This comparison concerns energy
exchange in these replays. It cannot infer what the solutions would
look like if radiation or H₂ chemistry were removed.

## Conservation across a moving face

The velocity is stored at faces and the internal energy at cell
centers. Each cell contributes half its mass to each bounding face.
Let L and R denote the masses of the inner and outer cells. Let
A and B be their respective outward traction magnitudes at the
face, including the area factor. The internal contribution to the
face acceleration is 2(A − B)/(L + R). For displacement d, the
inner cell spends A d on work and receives L d (A − B)/(L + R)
in kinetic energy. Thus the outward energy transfer is

```text
d (R A + L B) / (L + R).
```

Evaluate this expression separately for pressure and tensor stress.
Use d = Δt (u_old + u_new)/2 to avoid subtracting nearly equal
radii. Each interval includes the appropriate half-mass shares of
gravity and radiation force work, with gravity from the gas and the
prescribed halo. No traction is inferred from the energy residual.

All fields after the two time words in the work tables are specific
energies in erg/g. The inward boundary contributes its outward flux
with a plus sign, the outward boundary with a minus sign. Define
the mechanical discrepancy as

```text
mechanical_error = kinetic + compression + viscosity
                 − (pressure_in − pressure_out + stress_in − stress_out)
                 − gravity − radiation
```

Here `radiation` is force work in the momentum equation. The gas ledger
uses `stored = compression + viscosity + line + continuum + error`.
The last two radiation exchange terms use H₂ line power and the
six solved group balances. Retain the signed residual of that gas
ledger separately. Each step checks all 15 original cells and the
three unions in the table against the same gross force scale and
rounding allowance as the independent momentum check, weighted by
absolute midpoint velocity and each face's share of the mass.
The maximum normalized mechanical discrepancy was below 7 × 10⁻¹⁶
on the four completed grids. This tests discrete bookkeeping.

## Does refinement settle the amount and location of dissipation?

Across shells 11–25 accumulated artificial viscous heating fell
from 6.477 × 10⁴² to 5.876 × 10⁴² erg (9.3%) between the two
minmod grids. In order of increasing enclosed mass, the first
cell reaching half the integrated heating spans 5.216–5.816 × 10³⁰ g
on the coarser and 5.816–6.133 × 10³⁰ g on the finer grid. These
intervals touch. The [deposition table](deposition.csv) gives total
heating in erg and the mass limits in g of the native cells reaching
10%, 50% and 90%. No subcell position or unique shock speed is
assumed. The table uses the actual upper sample of each time bracket.

The [bounded van Leer comparison](../limiter/README.md) had a smaller
RMS velocity difference at 100,000 s. By [200,000 s](middle/rms.csv)
the RMS velocity differences are 691 m/s with minmod and 703 m/s
with van Leer. Pressure improves from 28.1% to 23.6% at the upper
samples, while the RMS H₂ fraction differences increase from 0.00470
to 0.00663. The four sampled combinations for H₂ span 0.00416–0.00566
and 0.00584–0.00790 respectively. The two van Leer runs have
[1,121 and 1,283 corrections](middle/summary.csv) through their
upper samples. LW never failed alone. The [corresponding energy
ledger](harmonic/parents.csv) includes the actual sample times.

The [205-shell minmod trial](quarter/summary.csv) uses eight equal
radial parts in original cells 11–25. The initial 5,000.259 s trial
violated the 0.10 pressure change criterion (0.11345 in cell 59).
The next attempt accepted 2,500.130 s with peak change 0.05249.
The [25,000 s comparison](quarter/rms.csv) is the first quarter
of the earlier 100,000 s bracket. The upper-sample RMS velocity
difference falls from 131 m/s for two versus four parts to 107 m/s
for four versus eight. The sampled ranges overlap. The pressure and
H₂ differences also depend on the choice of sample. This is early
evidence only. The component limitations, including zero initial
molecular ions and omitted convection and turbulence, are unchanged.
No solver settings or production physics changed.

## Reproduction

Use the [verified mesh environment](../README.md). The first command
loads the four prior histories and new prefixes, checks hashes, and
reconstructs the trajectories and tables. The second also repeats
the last archived step on each of the three new prefixes from the
preceding checkpoint using pinned Julia drivers. Use fresh directories.

```sh
bash test/verify_ion_mesh_work.sh "$OUT/check"
bash test/verify_ion_mesh_work.sh "$OUT/cold" "$IV" "$TABLES"
PYTHONPATH=test:scripts python3 -B -m unittest discover -s test -p test_clock_diagnostics.py
```

The new archives retain van Leer steps 40–154 and 42–187 respectively
after comparing all earlier files against the 100,000 s archive.
The 205-shell archive retains steps 1–10 and the initial rejection.
For new runs use the [parent launch command](../README.md#reproduction)
with the corresponding `vanleer-driver` or `t8-driver` and solver
from the cold command. Use 2 or 4 and `vanleer`, or 8 and `true`.
Keep the original time target even for the shorter comparisons.
The 205-shell history and the two longer van Leer histories extend
beyond the prefixes used in this report.

In a cold replay, a new process reconstructed the 205-shell state
and repeated step 10 from step 9 (1,251 checks). Another process
reconstructed both van Leer grids and repeated steps 154 and 187
(1,604 checks). The saved states, held line powers, timestep choices,
clocks and per-step diagnostic files matched exactly.

For the explorer, serve the [four-grid replay](../density/endpoint/fine/README.md#reproduction).
Under **Gas energy across a mass range** the two selectors refer to
original shells. Choosing 21 through 22 follows the same mass on
all grids. The graph uses their native step times. Direct differences
are displayed only when both time words agree. The CSV contains all
steps of all four histories for the selected mass interval. It uses
the existing binary profiles without downloading more simulation data.

To exercise the browser with Playwright, set WORK to this directory
and URL to the server base URL including its trailing slash. The test
checks the accumulated contributions for 144 samples and the full
1,319-row history for shells 21–22 at 390 and 1,100 pixel widths.

```sh
node test/ion_phase_view.cjs "$URL" "$WORK/../density/endpoint/fine/at-density.csv" \
  "$WORK/../density/endpoint/arrival/channels/children.csv" "$WORK/energy/parents.csv" \
  "$WORK/energy/history.csv"
```
