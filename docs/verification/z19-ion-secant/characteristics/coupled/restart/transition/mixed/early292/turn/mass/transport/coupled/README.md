# Whole-ray H₂ transfer in a coupled hot cloud

This experiment starts at [checkpoint 291](../../../../leg/checkpoint-291/sha256).
It tests only the [frequency interval on each ray](../README.md).
The candidate skips bins outside every shifted H₂ profile on the
inward and outward legs. It retains continuum propagation through
all shells for the remaining bins, including gaps. The line data,
cutoff, quadrature, convergence tests, gas equations, LW group,
time integration and step controller are unchanged.

The [eight substeps](../../README.md) replay 2,484.7189247000706 s
with equal time caps. Both processes start from the original
checkpoint with cold workspaces. The other pair lets the
controller set the step sizes. The adaptive steps after 292
extend this diagnostic lineage. The local numbers 293–299 in
the two schedules refer to **different physical times**.

## Timings

| Schedule | Warmed steps | Simulated seconds | Reference | Candidate | Reduction |
|---|---:|---:|---:|---:|---:|
| Equal caps | 7 | 2,174.13 | 152.93 s | 131.54 s | 14.0% |
| Adaptive | 11 | 13,728.33 | 389.11 s | 345.85 s | 11.1% |

All 20 pairs of accepted solutions matched exactly, including
the two clock words, next timestep, gas state, energy records,
profiles and retained radiation history. The radiation stage
tables and all recorded error estimates matched through the
three adaptive retries. The fixed steps also match the original
refinement. Adaptive step 292 reproduces the earlier continuation
after one extra transfer to rebuild a cold cache.

The [step timers](results/steps.csv) cover the coupled solve
including in-step observers. Compare each [warmed pair](results/timing.csv)
from the second accepted step through the last on the same two-word
clock. Startup is expensive. For the fixed schedule the complete
fresh processes took 657 and 633 s, including Julia compilation,
checkpoint reconstruction and output. All four one-thread processes
ran on a shared machine with overlapping compilation. Each timing
comes from a single run. The counts of Newton iterations refer to
the accepted attempt. GMRES work and transfer counts include retries.
Peak RSS includes compilation and allocated bytes count cumulative
allocations. Neither measures the size of the physical state alone.
For the adaptive runs, warmed allocations rose from 11.06 to
11.34 GB and peak RSS fell from 6.91 to 6.83 GB. Both used 73
new line solves, 11 reuses and 833 GMRES iterations. With startup
included the entire adaptive processes took 906 and 860 s.

## Run 69 in the explorer

The [12-frame replay](view/snapshot.json) shows the adaptive
reference timings and extends the original clock by 16,213.04 s
from 291. Run 68 ends at the clock of the **first** Run 69 frame.
Use the physical time and elapsed time for comparisons across
refinements. The [motion table](results/motion.csv) includes
the parent sample. Its first mass coordinate follows the same
7.8541 × 10⁻⁷ solar masses as in Run 68. In the motion, exposure
and impulse tables, parts counts accepted intervals.

* The [attempt log](results/attempts.csv) shows three rejections
  at 294–296. Their shell 14 H₂ scores were 2.097, 1.727 and 1.229
  at a limit of 1.2. The largest adaptive LW score was 3.94 × 10⁻⁷.
  Removing it offline changes no decision. The [midpoint checks](results/lw-midpoints.csv)
  show no LW positivity retry. The same chemical component in
  shell 15 becomes limiting at 303. Keep the full coupled residual.
* [Shell 14](results/shell14.csv) passes 10,000 K between 294 and
  295. Its H₂ fraction falls from 0.25582 at 291 to 0.01099 at 303.
  The summed shielded forward exposure is 5.26 × 10⁻⁸ using
  [endpoint rates](results/lw.csv). The shielding prescription
  is extrapolated in the later steps. The signed net H₂ source
  is at most 5.83 × 10⁻¹⁰ of the sum of the absolute values of
  the six channels. HD exchange almost cancels the other channels.
  Rates are molecules cm⁻³ s⁻¹. Use the native net rate, since
  summing individually rounded rates can lose the entire signal.
* The first interior velocity stays outward after step 292.
  Its acceleration changes from +0.167 to −0.104 cm s⁻² at
  300–301. At 303 the face moves at +40.29 m s⁻¹, with pressure
  supporting 98.14% of gravity. At the selected mass, integrating
  the [sampled acceleration](results/impulse.csv) gives a velocity
  change within 0.76 cm s⁻¹ of the observed 3,551 cm s⁻¹.
  The maximum absolute [energy remainder](results/closure.csv)
  is 7.01 × 10⁻⁷ of the escaping H₂ energy or less, despite large
  opposing terms. These comparisons do not establish convergence.
* The [ion inventory](results/ions.csv) makes the main physical
  limitation visible. The inferred H⁻ and H₂⁺ require 34.48%
  of the central hydrogen nuclei at 303. Their omitted net charge
  is 34.71% of the electron density. The new profiles and central
  histories display the inconsistency directly. They do not add
  ions to the stored solution. See the [inventory definitions](../../../../ions/README.md).
  Pressure is sensitive to this approximation. This calculation
  cannot establish a physical bounce or protostar.

## How to reproduce

From this verification checkout, use [the same environment](../../README.md#reproduction),
solver `7dafa1ed41e8c15c987782523e3d5d6bf12e268e` and Julia 1.12.6.
The first command checks the [archived experiment](archive.sha256)
and rebuilds the results and explorer snapshot. The second reruns
the four calculations sequentially, regenerates native profiles and
recomputes the chemistry. Use fresh output paths.

```bash
bash test/verify_ray_cloud.sh "$SOLVER" "$Y" "$OUT/check-ray"
bash test/verify_ray_cloud.sh "$SOLVER" "$Y" "$OUT/new-ray" "$TABLES" "$PIN" "$SCHEDULE"
```

Here `TABLES`, `Y`, `PIN` and `SCHEDULE` are the four entries of
the parent input array in order. The script uses a source archive
of `1515ce5e2fa9dfaeb19d2c46064205e529e501b1` with the same Julia
manifest. Only `H2Lines.jl` and `H2Formal.jl` change in the solver.
The trial reader verifies the original checkpoint against the old
source hashes and records the candidate kernel, driver and parent
hashes in its own checkpoints. The two solvers never share mutable
state. HDF5 container hashes and timings may change on repetition.
The scientific comparisons check decoded fields, including the
embedded material state, after independently checking each contract.

During the original calculation the chemistry and profile readers
ran while the control was advancing. For that mode insert
`-L test/watch_stream_inputs.jl` before the reader script and
prepend the producer PID and output directory to the script's
arguments. The readers wait for atomic checkpoint publication
and use the ordinary digest and contract checks. Timing of this
polling has no effect on the simulation.

To check the displayed values with Playwright and Chrome, use a
local explorer URL selecting the adaptive snapshot. The test checks
mass tracking and exports at 375 and 1,200 pixels, including all
1,200 samples of each new ion diagnostic. The profile comparison
uses the stored Float32 precision. Histories use the native scalars.

```bash
r="$OUT/check-ray/results"
NODE_PATH=$(npm root -g) node test/explorer_mass.cjs "$URL" "$r/motion.csv" 12 "$r/lw.csv" "$r/ions.csv"
```
