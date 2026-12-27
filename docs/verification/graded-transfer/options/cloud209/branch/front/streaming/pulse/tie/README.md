# How the optical flux transition affects the second peak

These are sensitivity experiments on the 209-zone Run 110 grid. The
[patch](half-depth.patch) multiplies the mean of the adjacent shell
optical depths by a factor only in the group 2 flux transition.
The ramp still runs from 0.1 to 1. Decreasing the argument extends
the thin prescription. Extinction, source terms, mesh and solver
tolerances are unchanged. Start at step 3629 and advance 932647.427 s
(2.592e-8 initial free-fall times) to 136594496840000 s. All four
paths reproduce their last accepted state exactly on restart.

Face 125 has two local maxima. The first stays within 0.001 solar
luminosities of 20.177 in all four [sampled histories](curves.csv).
The second responds strongly to the transition. Times are measured
from the common starting state. Peak times use accepted samples and
have finite cadence uncertainty.

| Depth factor | Steps | H₂ transfers | Second peak (solar luminosities) | Time (s) | Shift / initial free-fall time | Integrated light change |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 58 | 233 | 19.043 | 409379 | 0 | 0 |
| 1, quarter time error tolerance | 121 | 490 | 19.041 | 414193 | +1.34e-10 | see [tight comparison](tight-errors.csv) |
| 0.5 | 58 | 233 | 21.296 | 503455 | +2.61e-9 | +8.73% |
| 2 | 49 | 197 | 16.569 | 328893 | −2.24e-9 | −3.62% |

Relative to nominal, [maximum waveform differences](errors.csv) at
face 125 reach 27.30% and 15.05% of the nominal peak. Tightening time
integration alone gave 0.233% of the tighter peak. In shell 110 the
temperature discrepancies reach 21.41 and 15.07 K during the interval,
then fall to 1.94 and 0.88 K at the endpoint. In shell 111 the maximum
absolute H₂ fraction differences are 0.00165 and 0.000877. A central
temperature check alone misses the effect (less than 0.006 K change).

The reduction in work at double depth accompanies a substantial shift
in emitted light. Keep production settings unchanged. This comparison
isolates sensitivity to a closure choice. It cannot establish the
correct flux or replace spatial convergence and angular transport tests.

## Reproduction

Follow the [pulse setup](../README.md) for reference and tight.
Use absolute paths for the unmodified f441d875 checkout QT, the
experiment directory d (parent of this file's directory), verified
line tables LIT, Run 110 directory B and common output directory OUT.
Run sequentially from the integration repository root with one Julia
and one BLAS thread.

```sh
for mode in half-depth double-depth; do
    trial=$(mktemp -d)
    git -C "$QT" archive f441d875 -- src scripts data configs Project.toml | tar -x -C "$trial"
    cp "$QT/Manifest.toml" "$trial/"
    factor=0.5
    if [ "$mode" = double-depth ]; then factor=2.0; fi
    sed "s/0[.]5[*]pair/$factor*pair/" "$d/tie/half-depth.patch" | (cd "$trial" && patch -p1)
    julia --project="$trial" --startup-file=no --compiled-modules=existing \
      "$d/replay.jl" "$LIT" "$B" "$OUT/$mode" trial
    end=$(awk -F, '$1=="restart"{print $2}' "$OUT/$mode/steps.csv")
    python3 -B scripts/compare_cloud_states.py "$OUT/reference/step-3687.h5" \
      "$OUT/$mode/step-$end.h5" > "$OUT/$mode-end.csv"
done
PYTHONPATH=scripts python3 -B "$d/compare.py" --tie "$B" "$OUT" "$OUT"
```

## Frozen spherical angular transfer

At each of 13 face-125 maxima, examine the face one shell beyond the
identified source shell. [Snapshot extraction](angles.jl) uses the
original continuum coefficients and checks the stored spatial residual
against the two flux prescriptions. [Faces](angular/faces.csv) lists
the CMB group energy density in erg cm⁻³, flux factor h = H/J, thin
weight, mass-weighted drag depth, and powers for the thin and moment
rows, their zero-storage solution and the evolving flux in solar units.
The drag depth differs from the depth argument of the weighting ramp.

[Formal solutions](angular/formal.csv) integrate intensities on the
original tangencies, first with Titan's monotone Bézier reconstruction
and then with a uniform source within each shell. Both use the same
frozen scattering contribution, extinction and incident bath.
[Independent integration](angles.py) uses exponential attenuation
through exact spherical chords for the uniform-shell case.
[Quadrature](angular/quadrature.csv) uses divisions zero for native
tangencies and linear interpolation in angle cosine. Positive counts
give the number of two-point Gauss panels between shell tangencies
after a square-root coordinate change.

| Step | Face | Native h | Constant h, same rays | Constant h, 16 panels | Native formal power | Constant formal power, same rays | Evolving power |
|---|---:|---:|---:|---:|---:|---:|---:|
| 3631 | 111 | 0.420 | 0.652 | 0.642 | 14.12 | 127.68 | 19.79 |
| 3663 | 111 | 0.381 | 0.719 | 0.713 | 12.72 | 223.18 | 18.65 |

Across all 13 samples, changing the source reconstruction changes h by
0.210 to 0.354 at fixed angles. Refining angles for the constant source
changes h by at most 0.01055. Going from 8 to 16 panels changes h by
less than 2.8e-7 and power by less than 1.3e-7 fractionally. The two
implementations of uniform-shell transfer agree within 1e-12 relatively
on native rays. These angular error estimates apply to that reconstruction.

At step 3663, shell 110 has radial depth about 4348 versus 0.86 in
shell 111. Their source functions differ by a factor of 51. A constant
source extends the hot interior value right to the emitting surface.
The large spread calls for resolving this transition spatially.
Neither static power is an independent prediction of the evolving
luminosity. Titan uses normalized angular moments with separately
evolved radiation energy. The frozen calculation omits time dependence
and motion, and uses Titan's group means and existing scattering field.
It does not add any H₂ emission to the optical group.

To regenerate in a fresh directory A, use the original f441d875
project QT and the parent experiment directory d. Run the following
from the integration repository root. Compare regenerated CSV files
to the archived angular directory. The tests include vacuum, equilibrium,
uniform sphere, exterior luminosity conservation and snapshot checks.

```sh
julia --project="$QT" --startup-file=no --compiled-modules=existing \
    "$d/tie/angles.jl" "$LIT" "$B" "$A"
julia --project="$QT" --startup-file=no --compiled-modules=existing \
    "$d/tie/formal.jl" "$A" > "$A/formal.csv"
python3 -B "$d/tie/angles.py" "$A" > "$A/quadrature.csv"
PYTHONPATH="$d/tie" python3 -B -m unittest test_angles
```

## Spatial refinement of the frozen source and coupled split tests

[Spatial sweep](angular/spatial.csv) keeps extinction fixed within each
shell and restricts the original quadratic source exactly to finer
radial intervals. The fixed columns use the restricted polynomials,
whereas resampled columns rebuild the controls from the new centre
values. Width 3 refines three shells on each side of the measurement
face. Width 6 checks the window size. All original boundaries stay fixed.
The angular tangencies also refine. No new material information enters.

At step 3663, the fixed-source luminosity goes from 12.722 to 12.911
solar luminosities at 256 subdivisions per shell. The flux factor falls
from 0.38074 to 0.37228. At step 3631 the power rises from 14.118 to
14.350 and the flux factor changes by less than 0.00002 between those
endpoints. The two-way resampling gives 15.353 at 3631, overshooting the
fine result. This measures the numerical integration of a prescribed
profile. Source uncertainty from the underlying gas profile remains open.

For the coupled experiment, split shells 109–112 equally in radius with
the existing energy-balanced projection. Keep the original solver and
tolerances. All inputs are from Run 110 at f441d875. The identity
[control](splits/n1/steps.csv) advances two TR-BDF2 steps and repeats
the second exactly after loading the first. Neither two-way split is
suitable for physical comparison.

* At 3629 the [projection](splits/retry2/initial.csv) changes the
  temperature by up to 365.75 K. Three Newton rejections lead to
  backward Euler at 1930.45 s. The experiment requires TR-BDF2 and
  [stops](splits/retry2/failure.csv) before accepting that comparison.
* At 3210, ahead of the shock, the [projection](splits/early2/initial.csv)
  changes temperature by up to 55.60 K. All 23 attempts fail the
  [curvature check](splits/early2/failed-curvature.csv). At the
  minimum step of 0.0001 s, species component 6 in refined shell 111
  still scores 1.241 against 1.2. There are zero Newton rejections.

These are failed refinement experiments. Neither altered the ongoing
simulation. Conserving integrated energy and mass alone did not
provide smoothly evolving child states. Test an earlier split before
steep velocity and thermochemical gradients develop.

Use the same setup as above. The last two commands should exit with an
error after recording their respective logs. OUT is a fresh directory.

```sh
julia --project="$QT" --startup-file=no --compiled-modules=existing \
    "$d/tie/spatial.jl" "$A" > "$OUT/spatial.csv"
split_trial() {
    julia --project="$QT" --startup-file=no --compiled-modules=existing \
        "$d/tie/split_front.jl" "$LIT" "$B" "$OUT/$1" "$2" "$3"
}
split_trial n1 1 3629
split_trial retry2 2 3629
split_trial early2 2 3210
```
