# How much does chemistry limit physical timesteps in Run 110?

[Shell 117 at steps 4464–4476](shell117/README.md) covers the dissociation front and a timestep sensitivity test.

The timestep controller takes the largest normalized curvature over
all shells and variables. At steps 1535–1554 every controlling entry
was in shell 78, 18 from H₂ and two from H⁺. The median accepted step
fell from 3407 s in the preceding 20 steps to 1409 s. The shock marker
stayed at the same face even though shell velocities evolved.

The [million-second continuation](million/README.md) follows the shock
across nine more faces and measures the cumulative step reduction.
The [checkpointed controller](controller.md) reproduces the core replay
under the normal branch and resume commands.
The [radiation comparison](fluence/README.md) integrates flux differences
across the same interval for the trial and the tighter run.
The [later comparison](later/README.md) branches at step 1725 and
checks the next 15 shock transitions through Run 110 step 2631.

## Controlled change

In an isolated process divide **only** the chemistry curvature score
(family x, including every tracked chemical species) by four before
selecting the maximum. Use the same fourfold sensitivity test as the
[global trial](../passage/continuation/equal-clock/README.md). For a
smooth trajectory curvature scales as Δt², so the nominal increase is
twofold when chemistry alone limits the proposal. Other fields and
the growth controller can take over. No change to nuclear abundances'
error test, Newton convergence, line closure, reaction rates, transfer
or opacities. No production setting was changed.

| Interval | Accepted steps, control → trial | Mean Δt, s | Median Δt, s |
|---|---:|---:|---:|
| [Shell 78](summary.csv), 86123.36 s | 40 → 26 | 2153 → 3312 | 1611 → 2905 |
| [Core](core/summary.csv), 72462.86 s | 138 → 99 | 525 → 732 | 411 → 622 |

Control and trial use identical initial checkpoints and exact
two-part final clocks. Shell 78 starts at step 1514 and stops halfway
through archived step 1554. Core starts at step 954 and lands at the
scheduled output at 1092. The replay reuses the archived control
prefix, verifies the last full step and advances the terminal step.
It checks the core endpoint against disk. Both trials replay the final
two steps from a saved checkpoint with exact state equality. Compare
physical step counts directly. Control timings in steps.csv only cover
the last two steps.

## Physical comparisons

| Maximum endpoint difference | [Shell 78](state.csv) | [Core](core/state.csv) |
|---|---:|---:|
| Temperature, K | 0.166 | 4.06 |
| Velocity, km/s | 0.000280 | 0.00871 |
| Fractional density | 0.0000178 | 0.000463 |
| Absolute H₂ fraction | 1.84e−6 | 5.04e−6 |

The [shell 78 shock marker](passage.csv) stays at 2.58676 solar radii.
The [core marker](core/passage.csv) traverses the same three faces.
In both runs the later two transitions first appear at outputs within
119 s of one another. The largest difference between linearly interpolated
H₂ depletion times is 54 s in [shell 78](crossings.csv) and 5.5 s
in [shell 66](core/crossings.csv). All matching sampling brackets overlap.
These are discrete observations and do not establish substep accuracy.

The core velocity difference is smaller than the 0.0858 km/s global
trial difference. The largest IR flux change, 22173 erg cm⁻² s⁻¹
at face 119, is larger than the global trial difference. The
[separate substep study](../passage/continuation/equal-clock/tight/README.md)
shows unresolved sensitivity there. These are local experiments,
insufficient to choose a universal chemical accuracy target.

In passage.csv, elapsed and dt are seconds. The first dt precedes
the interval. x and T are shell H₂ fraction and kelvin, u is the
inner face velocity in cm/s. Radii, masses and accretion rates are in
solar radii, solar masses and solar masses per year. Trial rows are
labelled both in steps.csv and detail.csv by the shared checkpoint driver.
The factor lives only in the offline Julia process. Trial checkpoints
require the same override and must never serve as production restarts.

## Continuing the core test

The [next 200,000 s](advance/README.md) continue the core trial from its
own outputs and compare it to both Run 110 and a tighter integration.

## Reproduction

Use the Run 110 solver f441d875c83bb8623efc64991b166d2cfa9cf7f8,
its original Julia 1.12.6 environment, verified tables, one Julia and
BLAS thread and fresh replay and output paths. Run from the audit
checkout, setting interval to shell78 or core. Run each replay in
a separate Julia process.

```sh
d=docs/verification/graded-transfer/options/cloud209/branch/front/chemistry-clock
julia --startup-file=no --project="$solver" --compiled-modules=existing "$d/replay.jl" "$tables" "$run110" "$replay" "$interval"
julia --startup-file=no --project="$solver" --compiled-modules=existing "$d/passage.jl" "$tables" "$run110" "$replay" "$out" "$interval"
PYTHONPATH=scripts python3 -B "$d/measure.py" "$replay" "$out"
```
