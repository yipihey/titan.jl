# What reverses the first mass shell?

The [cooler starts](approach/README.md) test how much of the earlier
infall can be followed with moving shells and an evolving ion inventory.
They also measure exact H₂ transfer reuse and identify a loss of
precision in radiation group 6.

[Open the interactive replay](results/replay.html) · [Direction changes](results/turns.csv) ·
[All 240 substeps](results/steps.csv) · [Matched times](results/comparison.csv) ·
[Raw records and checkpoints](trials.tar.xz)

**The first inward turn is sensitive to a rapid change in the pressure gradient.**
The inner face stays at the origin. The first moving face encloses
3.36027 × 10²⁷ g and starts outward at 1,081.98 cm/s. At the shortest
startup step its initial gas pressure gradient gives +52.08 cm/s² and
gravity gives −51.49 cm/s². Just 18.01 s later the pressure term gives
+48.68 cm/s². The radiation acceleration is about +2.83 × 10⁻⁶ cm/s².
The two pressure gradients use the same swept face area and dual mass.

These are independent moving-shell experiments initialized from Run 69
at step 292. The [six-group calculation](../README.md) uses finite
molecular ions and H₂ line transfer with strict checks. It reads the
next recorded step duration once and evolves its own gas, positions,
velocities, radiation and chemistry thereafter. There is no replay of
the later archived radiation field or mass flow.

## Interpreting the first turn

The archived chemistry does not supply stored H⁻ or H₂⁺. In these
tests both start at zero. In the first 18.01 s the central temperature
rises from 51,864 to 54,280 K and H₂⁺ takes up 22.43% of hydrogen
nuclei. This is a large change in the particle inventory. The initial
composition is a limitation of starting at high density. This comparison
does not establish the actual ion abundance in a continuously evolved
cloud or resolve the timescale of this first adjustment.

The force and gas pressure work use the same mean of the endpoint
pressures. If the pressure changes near the beginning of an interval,
this quadrature gives the starting pressure too much weight. As a
diagnostic, multiply half the difference between the initial and final
pressure accelerations by the step length. That velocity difference is
+498.5 cm/s at 288.17 s, +122.5 cm/s at 72.04 s and +30.6 cm/s at
18.01 s. This is a comparison with endpoint pressure at fixed geometry.
Changing just the momentum equation would break its pairing with work.

| First step (s) | Later step (s) | First inward crossing (s) | Central T at 2,305.38 s (K) |
|---:|---:|---:|---:|
| 288.17 | 288.17 | 548.2 | 54,441.1 |
| 144.09 | 144.09 | 462.7 | 54,461.8 |
| 72.04 | 72.04 | 419.9 | 54,472.2 |
| 36.02 | 288.17 | 397.0 | 54,476.3 |
| 36.02 | 144.09 | 398.2 | 54,477.1 |
| 18.01 | 288.17 | 386.3 | 54,478.9 |

The last three rows subdivide only the first proposed interval into
equal parts. Every subsequent step starts from the unmodified endpoint.
Both 36-second cases share the same early samples. Their agreement
within 1.2 s overstates accuracy. The 18-second test shifts the turn
by another 10.7 s. These are linear interpolations between saved
velocities. The [crossing brackets](results/turns.csv) are wider than
the differences between some estimates. A sound next test is to carry
the ions from a much earlier cloud state and measure the pressure
impulse there. The experiment gives no basis for smoothing this wave
or switching off radiation or chemistry.

## Following the same mass for 13,832.26 seconds

| Step (s) | Inward (s) | Outward (s) | Inward (s) | Newton corrections | Wall time (s) |
|---:|---:|---:|---:|---:|---:|
| 288.17 | 548 | 6,187 | 11,813 | 293 | 318 |
| 144.09 | 463 | 6,125 | 11,683 | 481 | 550 |

There are three changes of direction at both resolutions. The later two
move by about 62 and 130 s. Across all 100 shells at 48 matched clocks
the largest differences were 23.38 K, 954 cm/s, 2.78 × 10⁻⁴ in the
fraction of hydrogen nuclei in H₂, and 12.79% in local LW energy.
Interpret these as differences between two resolutions. Neither run
has demonstrated spatial convergence or a hydrostatic core. Convection
and nuclear burning are absent. The angular closure is stationary.

Each process used one Julia thread and one BLAS thread on a shared
host. Peak resident memory was below 1.61 GB for each long run.
Times include cold compilation and writing all diagnostics. The
[archive](trials.tar.xz) also includes the unsuccessful charge test
under `failed`. Only verified runs contribute to the tables.

## Accuracy, restart and replay

Across all accepted cases the largest local energy defect was below
7.77 × 10⁻¹⁰ of the shell thermal scale. The maximum whole-cloud defect
was below 3.18 × 10⁻¹⁴ of that scale summed over the cloud and below
4.94 × 10⁻⁸ of the sum of absolute energy and work terms. The largest
scaled momentum defect was below 1.24 × 10⁻¹⁵. The line power mismatch
was below 1.90 × 10⁻¹³ of absolute refreshed power when comparing
volume exchange with differences of face luminosities. These discrete
checks cannot establish physical accuracy on their own.

In an initial 36-second test, the second step in shell 24 met the
Newton tolerance but failed the independent charge check. The mismatch
was 4.15 × 10⁻¹⁴ relative to the sum of free electron and negative ion
densities, about 187 machine epsilons. Enforce the existing inventory
target of 64 machine epsilons on H, charge, D and He before acceptance.
The independent sum permits another 64 for changing the summation order
and density conversion. The largest charge error in the same eight
short steps then fell below 29 epsilons. The solver takes further
Newton corrections as needed. No accepted abundances are edited.

Checkpoints preserve all 12 number densities, specific nuclear
inventories, gas energy, temperature and pressure, shell masses, radii
and speeds, radiation energy and flux in all six groups, the compensated
IR remainder, refreshed line powers and the fixed step clock. The
manifest identifies code, inputs, runtime and state digest. Restore
only in the same experiment with matching code and runtime.
Starting a fresh process after the first 288.17 s reproduced the next
seven steps exactly, including all iteration records and both subsequent
checkpoints. The archive reader also checks the saved fields against
the output and the restart tests reject mismatched controls, altered
runtime, overwrites and changed state bytes.

The replay includes the two long runs at their original saved resolution.
Select a shell for its history, or a common clock for a radial profile.
Export includes every native sample. The outer velocity is imposed,
so its momentum terms are blank. CSV viscosity uses the stored tractions.
The force audit separately reconstructs the tensor stress. Arrays in
the replay are compressed little-endian Float64 data. The browser
test checks 390 and 1,100 pixel widths, probe stability, playback and
CSV values at every central sample. The standard explorer server can
also expose this page at the relative path `reversal.html`. Set the
optional `reversal_sha256` keyword of `server` to the approved HTML
digest. The server verifies the digest before opening its socket
and serves that copy for its lifetime. Other files stay private.

## Reproduce

The first command checks archives and regenerates the tables and replay.
The second tests the browser view with Node and Playwright. The last
also exports both Julia solver revisions into fresh directories from
the local Git checkout, installs the pinned project manifest into each
and compares fresh runs to the archive. The reference used Julia
1.12.6, Python 3.12.7 and the same
H₂ and CIA root as the [parent experiment](../README.md).

```bash
bash test/verify_ion_reversal.sh "$OUT/check"
node test/ion_reversal_view.cjs "$OUT/check/results"
bash test/verify_ion_reversal.sh "$OUT/rebuild" "$IV" "$TABLES"
```

Use solver revision `0046cb11` for both long trajectories, the 32-part
comparison, the failed startup test and the original restart contract.
Use `2f1c0751` for the three startup studies with the tighter inventory
test. The original short comparisons at 1, 2 and 4 parts come from the
parent archive. Each resolution starts independently. None of the
experiments continues the flagship trajectory beyond a numerical stop.
