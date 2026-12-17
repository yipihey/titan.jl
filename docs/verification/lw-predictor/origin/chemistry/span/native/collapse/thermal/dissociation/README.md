# Central H₂ reversal and an infrared transport failure

The [integrated power-matching tests](matched/README.md) reproduce
the work counts below with an opt-in native solver and compare a
fresh calculation through three million years.

These are the independent [71-shell](main.csv) and [100-shell](deep.csv)
experiments started at z = 19 with the [native inputs](../../../README.md).
Both grids start at zero. They use the same configuration, fixed halo,
20,000 solar masses of gas, inflow and pressure fit. The first outer
face is at 53.8559 and 0.03 solar radii respectively. The finer run
continues the original 100-shell experiment on its own grid. The three
million year central density agrees to 7.1 × 10⁻¹¹ relative. The first
face forces sample different radii. At the smaller radius the initial
pressure gradient is poorly represented. Agreement in the early central
state does not establish late spatial convergence.

The [100-shell gravity audit](forces/README.md) follows Run 76 through
step 122 and measures the contribution of the enclosed mass residual
to the exported acceleration.

## The Jeans length shrinks relative to the first sphere

| Run 74 step | Central T (K) | Central density (g cm⁻³) | Local Jeans length / first radius | H nuclei in H₂ |
| ---: | ---: | ---: | ---: | ---: |
| 135 | 1484 | 2.09e-11 | 120.2 | 0.9904 |
| 153 | 2096 | 5.10e-9 | 9.42 | 0.9198 |
| 157 | 2203 | 2.19e-8 | 4.64 | 0.9285 |
| 158 | 2251 | 3.33e-8 | 3.81 | 0.9254 |
| 167 | 2524 | 2.76e-7 | 1.41 | 0.9095 |
| 200 | 2512 | 2.82e-7 | 1.39 | 0.9145 |

The first radius stays fixed. The uniform-gas Jeans reference uses
the EOS sound speed recovered from mean velocity and the recorded
Mach number. At step 200 the center is 12.58 times denser and 389 K
hotter than shell 2. The first face moves gas inward at 11.99 km/s.
Pressure supplies 0.1334 cm s⁻² outward against 0.2951 cm s⁻² inward
from gravity. The full momentum balance also includes advection, stress
and radiation. No stellar endpoint is inferred from this grid.

## Stage chemistry and transport

The [checkpoint reaction rates](chem.csv) are instantaneous. An
[independent neutral estimate](reverse.csv) at step 162 gives a
relaxation time of 0.195 s at fixed T and neutral inventory. The
step lasts 1.88 × 10⁶ s. This is a local linearized ideal-gas mode.
Forward and reverse reactions nearly cancel, so changing the partition
sum can strongly affect the net at fixed composition. For example, the
two H₂ level lists in the sensitivity calculation yield opposite signs
at step 200. Neither alternative was substituted into a simulation.

The [accepted-stage audit](balance.csv) starts at 151 and reproduces
eight consecutive checkpoints with fresh solver workspaces. It checks
both clocks, the full HDF5 files and every solver decision except wall
time. The tracer is shell mass times the fraction of H nuclei in H₂.
Integrate outer-face mass flux, advected tracer, diffusion and reactions
with the actual TR-BDF2 weights. Remove dilution using the initial
fraction times the integrated incoming mass. Normalize by final mass.

At step 158 chemistry contributes +0.00088319 and advection contributes
−0.0039356 to a measured change of −0.0030524. Mixing is zero with
convection enabled. Chemistry is already negative at the endpoint.
The maximum absolute closure error in the fraction over these eight
steps is 3.57 × 10⁻⁹. The output also reconstructs the first-face
momentum change from the measured dual masses and stage accelerations.

## Why the timestep collapses

In the [free replay from 153](transition.csv), the first 24 stage
evaluations pass both power checks. At step 165 shell 2 exceeds the
native annular bound by 3.83% in the midpoint solve and 18.71% at
the endpoint. At step 166 the accepted endpoint exceeds even the
continuous-angle bound by 4.90%. These checks use the illuminated
face of the first sphere and the next shell. The integral through the
center has zero inner power. The onset is specific to this replay
interval and grid. **Use Run 74 from step 165 for diagnostics only.**

At step 168, [all 20 Newton solves](retry.csv) converged. The native
controller counts four rejected attempts under `newton_retry`. Seven
individual stage checks failed, including a repeated endpoint and
backward Euler attempts. The infrared streaming correction in shell 2
required a negative corrected mean. At the first trial its starting
mean was 0.06838 erg cm⁻³ and the correction was −0.07142 erg cm⁻³.
The shell itself had optical depth 0.2125 at that evaluation.

For each stage, separately integrate the fixed source and extinction
along the angular characteristics. Bound outgoing power with the
recorded inner power, retaining nonnegative boundary illumination.
The [derivation](../../../../../../../../z19-ion-secant/newton/infrared/faces/README.md)
uses native annuli and a second upper bound for continuous angles.
A ratio above one violates a necessary condition for that shell under
the recorded coefficients. Ratios below one alone do not prove accuracy.
The accepted endpoint at step 168 exceeds these two bounds by 38.6%
and 12.8% respectively. The solver's positivity check on shell means
cannot guarantee a physically admissible outgoing flux.

## Same-time spatial transport experiment

The separate trial begins at checkpoint **164**, one accepted step
before the retries start at 166. It uses the existing distributed
illumination method, carrying the moment power into emerging rays during
the nonlinear solve. The incident background, physical inputs, error
tolerances, line convergence and rejection checks remain in place.
The trial changes the radiation discretization and cannot serve as
continuation of the original science calculation.

| Through the exact clock of step 200 | Accepted steps | Rejections | GMRES iterations | H₂ transfers | Integrated H₂ escape (erg) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 36 | 14 | 3419 | 250 | 6.439305e42 |
| [Shared power](shared/coupling.csv) | 9 | 0 | 678 | 50 | 6.439289e42 |
| [Halved intervals](half/coupling.csv) | 18 | 0 | 1114 | 91 | 6.439284e42 |

The elapsed interval is 3,400,636.169175837 s. Exact two-part clocks
require some short final caps. These counts include the trial with
a cold line cache. They are single-interval work counts. No general
wall-time speedup follows. Both trials used TR-BDF2 throughout.

All 54 trial stages passed both power checks and the independent
directional calculation. The maximum endpoint angular history discrepancy
on the audit scale was below 6.25 × 10⁻¹⁴. [Shell 2 infrared energy](shared/changes.csv)
changed from 0.0052641 to 0.049493 erg cm⁻³ and temperature changed
by 18.0 K between the original and shared-power solutions. Across
the two shared-power runs the [final differences](half/refinement.csv)
were at most 0.126% in infrared energy, 1.24 K in temperature and
0.000416 in molecular fraction. This test isolates an important
transport error. Both trials still inherit the coarse central shell
and previous history. Spatial, angular and independently initialized
tests remain necessary.

## Independent repeat with tighter time integration

Run 75 starts at z = 19 with the same 71 shells and one quarter of
the original embedded error tolerance. Its [unmodified replay](tight.csv)
reproduced the eight checkpoints after step 277 and their solver decisions.
In that window, shell 2 first exceeds the annular bound by 5.86% at the
end of step 280. The continuous-angle bound fails by 0.91% at step 282.
Both failures precede the first retry in the window. At the accepted
endpoint of step 285 the excesses are 38.9% and 12.9%.

Restart the comparison from 279 and target the step 285 clock, an
interval of 3,339,502.714422189 s. The [shared-power trial](tight-matched/coupling.csv)
passed both power checks in all 18 stages. The maximum angular history
error on the audit scale was below 4.11 × 10⁻¹⁴. There were five retries
in the control and none in the trial. The exact clock caps increased
the accepted count from 6 to 9 and accepted Newton iterations from
68 to 87. Total GMRES iterations fell from 1,252 to 757 and H₂ transfers
from 58 to 46. Counts use the replay sequences including cold starts.

At that clock the [largest temperature change](tight-matched/changes.csv)
was +17.36 K in shell 2. Its infrared energy increased from 0.000169
to 0.05095 erg cm⁻³ and its H₂ fraction fell by 0.00485. The two
comparisons use different physical intervals. Both inherit the
unresolved center. Neither supplies a converged stellar initial state.

The Lyman–Werner field changed much less. At the comparison clocks the
maximum absolute difference divided by the original peak was 2.40%
in [Run 74](lw74.csv) and 2.25% in [Run 75](lw75.csv). For Run 75
the endpoint unshielded forward rate changed from 2.542 × 10⁻¹³ to
2.485 × 10⁻¹³ s⁻¹. Holding that rate difference fixed for the entire
comparison interval gives a destruction probability difference of
about 1.9 × 10⁻⁸ in the weak-field limit. This is a scale estimate.
It cannot exclude a transient pulse or establish an integrated dose.
Retain the [strict final solve](../README.md) and test any provisional
LW relaxation against the gas response at each stage.

## Reproduction

Use the environment and line tables in the [parent guide](../README.md).
Extract through thermal.tar.xz into a disposable directory first.
Here `root` is that extraction, `IR` is the clean native 12000331
project, and `LIT` is the original table directory. Run each Julia
replay in its own process with one thread and single-thread BLAS.

```bash
set -eo pipefail
export PYTHONPATH=scripts
p=docs/verification/lw-predictor/origin/chemistry/span/native/collapse/thermal/dissociation
levels=docs/verification/continuum/gain/coupled/long/chemistry/dissociation/dunham.csv
(cd "$p" && shasum -a 256 -c archive.sha256)
tar -xf "$p/turn.tar.xz" -C "$root"
run="$root/z71-collapse"
python3 -B scripts/native_collapse.py --central --lw "$root/z71" "$root/z71-1M" \
    "$root/z71-3M" "$run" | cmp - "$p/main.csv"
python3 -B scripts/native_collapse.py --central --lw "$root/z100" "$root/z100-1M" \
    "$root/z100-3M" | cmp - "$p/deep.csv"
python3 -B scripts/cloud_chemistry.py "$run" 130 200 --zone 1 | cmp - "$p/chem.csv"
python3 -B scripts/cloud_dissociation.py "$LIT" "$levels" "$p/chem.csv" \
    --solver "$run/solver.csv" | cmp - "$p/reverse.csv"
python3 -B test/check_native_central.py "$run" "$root/rise" | cmp - "$p/balance.csv"
python3 -B test/check_native_retry.py "$run" "$root/split168" "$root/faces" | cmp - "$p/retry.csv"
python3 -B test/check_native_transition.py "$run" "$root/early" | cmp - "$p/transition.csv"
# The standalone angular audit needs the original bath at time zero.
# Supply that checkpoint only on this temporary extraction.
cp "$root/z71/ck/ck_000000000.h5" "$run/ck/"
python3 -B test/check_cloud_ir_window.py "$run" "$root/seed-full.sha256" \
    "$root/shared" 200 "$root/check-shared" 164
python3 -B test/check_cloud_ir_window.py "$run" "$root/seed-full.sha256" \
    "$root/half" 200 "$root/check-half" 164 --halves-of "$root/shared"
diff -r "$p/shared" "$root/check-shared"
diff -r "$p/half" "$root/check-half"
tar -xf "$p/tight.tar.xz" -C "$root"
repeat="$root/repeat"
control="$repeat/control"
(cd "$control" && shasum -a 256 -c "$repeat/tight.sha256")
python3 -B test/check_native_transition.py "$control" "$repeat/tight" | cmp - "$p/tight.csv"
python3 -B test/check_cloud_ir_window.py "$control" "$repeat/tight-matched-full.sha256" \
    "$repeat/tight-matched" 285 "$root/check-tight" 279
diff -r "$p/tight-matched" "$root/check-tight"
python3 -B scripts/lw_budget.py --pair "$run/ck/ck_000000200.h5" \
    "$root/shared/trial-173.h5" | cmp - "$p/lw74.csv"
python3 -B scripts/lw_budget.py --pair "$repeat/tight/trial-285.h5" \
    "$repeat/tight-matched/trial-288.h5" | cmp - "$p/lw75.csv"
```

For fresh replays restore the archived source, preserve every input
and write into a new directory. Observer methods are process-local.
The free control begins at 153. The matched tests share only their
initial state and the prescribed clock targets. The work budget and
clock stopping policy have no role in the physical residual.

```bash
cp -R "$root/z71/source" "$run/source"
trial=$(mktemp -d)
j=(julia --startup-file=no --project="$IR" --compiled-modules=existing)
"${j[@]}" test/native_central_window.jl "$run" "$LIT" "$trial/rise" 152 159
"${j[@]}" test/native_retry_trace.jl "$run" "$LIT" "$trial/split168" 168
faces=("${j[@]}" scripts/cloud_ir_faces.jl)
"${faces[@]}" --start=153 "$LIT" "$run" "$root/early.sha256" "$trial/early" 167 1
"${faces[@]}" "$LIT" "$run" "$root/seed.sha256" "$trial/faces" 168 1
"${faces[@]}" --distributed --start=164 "$LIT" "$run" "$root/seed.sha256" "$trial/shared" 200 1
"${faces[@]}" --distributed --start=164 --schedule="$trial/shared/sequence.csv" \
    "$LIT" "$run" "$root/seed.sha256" "$trial/half" 200 2
# The repeat archive contains a selected window only. Supply the
# original runtime record and its pinned state for restore(). Each
# replay loads the indicated later initial state separately.
base75="$root/z71-fine-collapse"
cp "$base75/latest.toml" "$control/"
cp "$base75/ck/ck_000000189.h5" "$control/ck/"
cp -R "$root/z71/source" "$control/source"
"${faces[@]}" --start=277 "$LIT" "$control" "$repeat/tight.sha256" "$trial/tight" 285 1
"${faces[@]}" --distributed --start=279 "$LIT" "$control" "$repeat/tight-matched.sha256" \
    "$trial/tight-matched" 285 1
```

To regenerate the continuous runs, use the parent 71-shell instructions
with 135 additional steps on the last branch, retaining the 10 Myr
target. Use 196 additional steps after step 89 for Run 75.
Branch the independently evolved 100-shell run at 100,000
years to 1 Myr and then 3 Myr with the same branch commands and 512
step budget. Earlier guides describe those inputs. Real-time counters
vary. Do not install an offline trial checkpoint as a production restart.
