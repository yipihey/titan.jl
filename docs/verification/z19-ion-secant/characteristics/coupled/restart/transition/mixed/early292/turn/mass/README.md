# What controls the hot cloud step?

[Run 68](view/snapshot.json) is a time refinement of a single
2,484.7189247000706 s interval on the experimental mixed IR branch.
It begins at [checkpoint 291](../../leg/checkpoint-291/sha256). Its
local step numbers 292–323 all lie within the original step 292.
Run 67 ends earlier on this branch. These tests use 100 fixed
radial shells with the original chemical model, static halo, H₂
line transfer and radiation coupling. They do not establish a
physical protostar or a continuous evolution through stellar death.

## Lyman–Werner accuracy

The [original attempt](../../weak.csv) reached a normalized error
of 1.00127 in the molecular hydrogen fraction in shell 14. Its
LW score was 8.06 × 10⁻⁸ against the same 1.2 limit. We recompute
the maximum excluding both group 3 and the redundant radiation
maximum. The [per-step results](results/lw.csv) also test the
intermediate positivity decision separately. Changing the timestep
score offline cannot measure the cost of radiation inside Newton.

All 56 refined steps had their largest error in group 1 (IR).
LW changed no maximum and triggered no intermediate retry. The
last column below is the largest single-step absorption sensitivity
in the temperature-selected shells. The preceding two columns
sum over shell 14 for the full 2,485 seconds.

| Steps | Peak LW score | Direct exposure | Exposure change if lagged | Absorption sensitivity |
|---:|---:|---:|---:|---:|
| 1 | 8.06 × 10⁻⁸ | 1.59 × 10⁻¹² | 1.17 × 10⁻¹² | 0.0197 |
| 8 | 1.28 × 10⁻⁹ | 8.81 × 10⁻¹³ | 1.40 × 10⁻¹³ | 0.000579 |
| 16 | 3.21 × 10⁻¹⁰ | 8.40 × 10⁻¹³ | 6.97 × 10⁻¹⁴ | 0.000153 |
| 32 | 8.02 × 10⁻¹¹ | 8.21 × 10⁻¹³ | 3.48 × 10⁻¹⁴ | 0.0000393 |

In the finest trial the shell 14 H₂ fraction fell by 26.6%.
Its log change was −0.30897. The unshielded exposure was
1.26 × 10⁴. Freezing the band on chemical grounds alone would
ignore an absorption sensitivity still nearly 40 times the 10⁻⁶
Newton scale in the temperature-selected shells.

For the forward reaction alone, a rate error held for one step
changes log molecular survival by −Δt δk. The [comparison](results/lw-summary.csv)
uses two different tests.

* For each accepted solution compute the endpoint rate per molecule
  with its inclusive outward H₂ column and local temperature. Multiply
  by Δt and sum over the same interval in shell 14. Compare this to
  the **total** log change of the H₂ fraction in that Eulerian shell,
  including transport, reverse reactions and all other species.
  The separate incident exposure uses the TR–BDF2 quadrature
  Δt C [(1 − c₂)(E₀ + Eγ)/2 + c₂ E₁] before shielding.
  The intermediate column is unavailable, so the shielded sum uses
  right endpoints. Neither exposure is a measured dissociation count.
* Substitute the preceding field for the endpoint field at fixed
  final material. Record Δt |δk| and Δt c κ₃ |δE₃| / cₛ² separately.
  The latter tests the continuum absorption term at fixed opacity.
  It can be very large for a stiff near-thermal band even while
  net heating is small. It cannot predict a coupled temperature error.

The `valid_` columns impose only the shielding temperature range
10–10,000 K at the start, TR stage and endpoint. Thirteen interior
shells exceed this range. Even in shell 14 the outward shielding
law for incident radiation has no validation for photons emitted
locally or coming from the centre. Direct energy exchange from
LW dissociation remains missing. The very large incident exposure
makes the small shielded result sensitive to those assumptions.

Use the [guarded intermediate prediction](../../../../../../../../../lw-predictor/stage/lines/span/control/README.md)
only where its exposure and energy tests pass. Keep the joint
residual, physical constraints and final verification. Use full
prediction in this hot window. A brightening source requires time
resolution or a bound on illumination inside the step. Faint
endpoints alone can miss a pulse.

## Motion at the same enclosed mass

![Original cloud and separate driven shell histories](results/velocity.svg)

Follow 1.5617639298620323 × 10²⁷ g, the mass inside face 1 at
step 279. It lies inside the central cell throughout this window.
Use r = (3m / 4πρ)^(1/3) and interpolate the velocity linearly
between the stationary origin and the first interior face.
With fixed cell radius R, shell mass M and outward mass flow F,
the inferred radius rate is r F/(3M). The rate of the sampled
velocity is (r/R) dU/dt + u F/(3M) for face velocity U. The
[force table](results/motion.csv) separates this sampling term
from the Eulerian momentum budget. The [summary](results/summary.csv)
uses trapezoidal integrals of saved outputs. The radius rate can
differ from interpolated velocity because of the spatial flux
reconstruction. The sampled trajectory is a diagnostic.

The [two-shell comparison](../../../../../../../../../primordial-cell/stages/motion/README.md)
has a prescribed exterior and carried molecular ions, beginning
at 279. Its state has already diverged at 291. The different
sign histories cannot be attributed to a single change in physics.

All three coupled histories show a single sampled change from
infall to outflow. Linear interpolation gives 703.81, 703.58
and 703.49 s at 8, 16 and 32 steps. The finest saved samples
bracket the crossing between 698.83 and 776.47 s. Closeness of
the estimates does not exclude faster unresolved motion.
On the finest history, integrated pressure and gravity contribute
+100,344.51 and −99,162.41 cm/s respectively. Including the
other terms gives +1,181.829 cm/s, within 0.001 cm/s of the
measured change. The radius change differs from the integral of
the interpolated velocity by 582 cm and from the integral of
the continuity estimate by 9 cm.

## Accuracy and cost

The [endpoint profile comparisons](results/profiles/order.csv)
give maximum relative differences of 4.45 × 10⁻⁶ in H₂ and
1.06 × 10⁻⁶ in temperature between 16 and 32 steps, both in
shell 14. The IR scalar differs by 3.19 × 10⁻⁴ in shell 32.
The location changes with resolution. These comparisons test
time discretization over one interval and leave spatial resolution,
earlier evolution and chemical validity open.

The [timings](results/timing.csv) exclude the first eighth of
the interval from each run to compare 2,174.13 s of physical
evolution. The runs took 147, 303 and 586 s respectively in step
timers, including diagnostic work. Peak process RSS including
compilation was 6.46–7.31 GB. Each refined step used eight Newton
iterations. Neither Newton nor the error test rejected a step.
The 32-step warmed sample used 6,180 IR sweeps and 140 H₂ transfers.
Operation counts do not establish the time spent in each kernel.
The [coupled profiles and paired transfers](transport/README.md)
attribute about 73% of solver samples to H₂ line transfer in the
eight-step refinement. IR transport dominates cumulative allocations.
Including cold startup, the 32-step process took 1,153 s.
The packed profile payload is 280,656 bytes, down from 1,856,000
bytes of Float32 arrays. Use the native checkpoints in
[the archive](trials.tar.xz) for precision work.

In the explorer, choose Run 68 and plot **LW · absorption change
with previous field** and **LW · H₂ exposure change within
temperature range** against step or recent time. Use **Track mass**
in Probe for a fixed enclosed gas mass in solar units. Leaving the
input blank uses the centre of the chosen zone. The Core histories
use the native mass coordinates. Interactive sampling uses the
packed log coordinates, so narrow or unresolved shells can give
gaps or an uncertain zone assignment.

## Reproduction

Use the [parent setup](../../README.md#reproduction) with
Julia 1.12.6, solver `7dafa1ed41e8c15c987782523e3d5d6bf12e268e`,
and the pinned four inputs. From this verification checkout, set
`SOLVER` to that solver project and use fresh output paths.
Recheck the recorded checkpoints and regenerate the tables, plot
and compressed replay as follows.

```bash
bash test/verify_core_motion.sh "$Y" "$SOLVER" "$OUT/checked"
bash test/verify_lw_work_control.sh "$OUT/weak"
```

To recompute the refinements sequentially, use the same
single-thread environment as the verification script. The three
reference experiments used separate one-thread processes concurrently.
This changes timing. HDF5 container bytes can vary across runs.
Use the archived files for exact hash comparisons.

```bash
export PYTHONPATH=test:scripts
v="$p/early292"
d="$v/turn/mass"
run="$OUT/fresh"
mkdir "$run"
mkdir "$run/ref"
{ head -1 "$v/leg/steps.csv"; tail -1 "$v/leg/steps.csv"; } > "$run/ref/steps.csv"
"${j[@]}" test/cloud_core_replay.jl "${inputs[@]}" "$v/leg" "$run/original" 291 292 1
for n in 8 16 32; do
    "${j[@]}" -L scripts/ir_refine_restart.jl -L scripts/mixed_energy_observer.jl \
        -L scripts/observe_hot_stages.jl scripts/ir_mixed_trial.jl "$run/ref/steps.csv" "$n" \
        "${inputs[@]}" "$v/leg/checkpoint-291" "$((291+n))" "$run/x$n"
    bash test/verify_hot_steps.sh --lw "x$n" "$v/leg" "$run" "$run/check-x$n" "${j[@]}"
done
"${j[@]}" test/cloud_core_replay.jl "${inputs[@]}" "$v/leg" "$run/profiles" 291 292 8 16 32
python3 -B test/check_core_motion.py "$run" "$Y" "$run/results"
python3 -B test/pack_core_motion.py "$run" "$Y" 32 "$run/view"
NODE_PATH=$(npm root -g) node test/explorer_mass.cjs "$URL" "$d/results/motion.csv" 32 "$d/results/lw.csv"
```

For the last test use the local viewer URL selecting Run 68,
with Playwright and Chrome installed. It checks native velocity,
radius and LW history exports at phone and desktop widths.
