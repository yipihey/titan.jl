# Radiation balance in the first hot core

[Cost and residuals](check/cost.csv) · [Shell peaks](check/peaks.csv) · [Precision test](check/terms.csv) · [Angular energy](check/angles.csv) · [Profile differences](check/profiles.csv) · [Raw stages](exchange426.tar.xz)

The [Run 93 replay](../README.md) accepted an 88.68840188820754 s step
from checkpoint 425 with 29 linear iterations. Its largest integrated
radiation residual was 58.48 times the radiation stored in one shell.
All tests here start from that same checkpoint and reach the exact
two-word time at 427 with all six groups, chemistry, H₂ line transfer,
convection and the same tolerances. Only the arithmetic of the proposed
update changes. The original continuous trajectory is separate.

## What a large residual means here

In the first trapezoid of **control1**, group 4 in shell 9 has an
energy equation residual of −1.8732 × 10³⁴ erg/s. The net continuum
term alone is −1.8729 × 10³⁴ erg/s. Storage is +5.40 × 10²⁹ erg/s and
the comoving flux divergence is +3.02 × 10¹⁹ erg/s. The equation
also includes atomic exchange, advection, work and bin-edge terms.
Large opposing absorption and emission terms make the net source
sensitive to the last few bits of the photon energy.

At fixed coefficients the slope in energy density is

    S = V/h + θ m c κ_E

where h is the implicit stage duration, m the stage shell mass and
θ the time centering. The local correction −R/S here is only
4.49 × 10⁻¹⁵ of the group energy, about 40 adjacent Float64 spacings.
On a copy of the stage, applying the positive diagonal candidates
in groups 2–6 and recomputing the material response changes this row
to −2.12 × 10³⁰ erg/s. That experiment alone says nothing about
acceptability in the full solve.

The independent audit reads all 25,452 radiation rows from 42 stages,
using the accepted powers saved by the solver.
It requires replayed powers to agree exactly. It evaluates the continuum
product and stage mean as exact rational numbers from the binary inputs.
The rounding allowance covers the compensated product remainders and
mass multiplication, with a second-order term on gross absorption
when the net exchange is tiny. The checks also reconstruct stage
integration, heating and cooling signs, and the angular moments using
cylinder volumes at 64 decimal digits. The initial CMB is read from
the same trajectory's step zero. The two coarsest controls match
the previous endpoint datasets and coupled power records exactly.

## A single additional correction opportunity

The control at `5e604629` uses the diagonal correction when gas closure
fails, including separate gas equations that fail their dimensional
test. In the **all** trial every shell can try the same correction
in groups 2–6 at ordinary Newton convergence. The **ir** trial includes
group 1 and adds its increment to both words of the IR energy using
extended precision. The low word is used for storage. The explicit
absorption law still uses the represented high energy with its
compensated stage mean. Neither trial modifies the angular history
by hand.

Only positive, unmasked candidates within the remaining Newton update
budget are eligible. The full residual is recomputed with the held H₂
field. Updates must improve the summed absolute radiation residual,
satisfy gas closure in every shell, preserve the thermal row choices
and pass the original merit and convection checks. A failed optional
proposal leaves the original state and recovery path available. H₂
transfer and angular acceptance still follow. No threshold was added.
These are process-local tests, with no change to the live solver.

| Variant | Steps | Linear iterations | H₂ transfers | Worst shell ratio | Absolute residual (10³⁶ erg) |
|---|---:|---:|---:|---:|---:|
| control | 1 | 29 | 6 | 58.48 | 8.74 |
| all | 1 | 29 | 6 | 5.79 | 1.25 |
| ir | 1 | 29 | 6 | 2.99 | 0.556 |
| control | 2 | 52 | 11 | 28.54 | 16.20 |
| all | 2 | 46 | 11 | 4.94 | 1.36 |
| ir | 2 | 51 | 11 | 1.57 | 0.541 |
| control | 4 | 99 | 21 | 19.16 | 14.43 |
| all | 4 | 89 | 21 | 2.31 | 1.41 |
| ir | 4 | 93 | 21 | 0.704 | 0.673 |

The ratio sums absolute stage powers times quadrature durations across
all groups in a shell, divides by that shell's total stored radiation
at step end, then takes the maximum over shells and steps. The last
column sums the numerator over the full interval and grid. Neither
is a fractional solution error. No attempt was rejected. The additional
snapshot has a cost. Counts do not establish a wall-time improvement.

## Remaining limitations

* At fixed step sizes, comparing **ir** with **control**, maximum
  absolute differences over the three final profiles are below
  5.83 × 10⁻¹¹ K in temperature and 7.33 × 10⁻¹⁵ in H₂ fraction.
  The IR flux changes by less than 4.86 × 10⁻¹⁶ of the control peak.
  Across all stages the maximum angular energy discrepancy is below
  5.09 × 10⁻¹⁰ of the scalar energy and no directional energy is negative.
* For **ir**, more than 99% of the remaining absolute power integral
  in groups 2–6 on each schedule comes from rows with a frozen
  correction within half a spacing in its direction. This diagnosis
  uses the local diagonal. It cannot establish a lower bound on the
  full nonlinear system. Repeating this diagonal update offers little
  room for improvement. A better test would preserve the small
  radiation departure from equilibrium explicitly.
* The IR flux changes by 1.105% of the finer peak between one and
  two steps and 0.654% between two and four. The sum of absolute
  total energy imbalances rises from 9.70 × 10³³ to 1.32 × 10³⁵ erg
  as the step is refined. These unresolved time and conservation
  errors preclude selecting a larger production timestep from this
  test. The [prescribed ray experiment](../../../cloud-envelope/transport/paths/README.md)
  isolates a separate source of IR transport error.

## Reproduction

Use the [parent archive](../README.md) extracted in `work`. Its `pair`
directory supplies the initial and reference checkpoints. The two older
replays in that archive are exact controls for the new stage capture.
The intermediate files named mid-*.h5 are stage buffers with the old
clock. Use the step record and γ for their physical time. They cannot
be used to restart the trajectory.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1
d=docs/verification/lw-predictor/protostar/exchange
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/exchange426.tar.xz" -C "$work"
python3 -B -m unittest test_continuum_stage test_thermal_retry test_native_surface_window
python3 -B test/check_continuum_stage.py "$work" "$work/exchange426" "$work/exchange-check"
diff -r "$work/exchange-check" "$d/check"
```

To rerun from the parent inputs set `X` to the compiled project at
`5e6046298d7b60e85b9d2466c9f4f2c6ae90726e` with the same manifest,
Julia 1.12.6 and verified `LIT` molecular tables. Use a fresh Julia
process per variant. No installed method or checkpoint is modified.

```bash
fresh="$work/repeat426"
mkdir "$fresh"
cp "$work/exchange426/ck_000000000.h5" "$fresh/"
jl=(julia --startup-file=no -t1 --compiled-modules=strict --project="$X")
for arm in control all ir; do
    "${jl[@]}" test/continuum_trial.jl "$arm" "$LIT" "$work/pair" "$fresh/$arm"
    "${jl[@]}" -O1 test/continuum_stage.jl "$LIT" "$work/pair" "$fresh/$arm"
done
python3 -B test/check_continuum_stage.py "$work" "$fresh" "$fresh/check"
diff -r "$d/check" "$fresh/check"
```
