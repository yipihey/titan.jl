# What sets the infrared flux near the core?

**Keep the incoming CMB and evolve signed departures from it.** In
[Run 100](../README.md), net energy leaves the cloud while the radiation
energy density at the outer edge is almost entirely background. At the
transition to transparent gas much deeper inside, resolving the angular
distribution and the radial gradient matters more than the incident
intensity. The two tests below separate these effects.

The [travel time tests](delay/README.md) trace the signal reaching
the cloud edge and measure the phase and amplitude of an imposed
variation at the inner transition to transparent gas.

[Illumination](illumination.csv) · [Uniform spheres](uniform.csv) ·
[Reference](reference.csv) · [Static differences](static_errors.csv) ·
[Transition](transition.csv) · [Solver work](work.csv) ·
[Time error](controller.csv) · [Integrated flux](flux.csv) ·
[State differences](fields.csv) · [Angular means](angular.csv) ·
[Raw archive](angles.tar.xz) · [Checksums](inputs.sha256)

## What if the incoming intensity changed?

Take the material at step 1021 and prescribe its effective sources
and extinction. The calculation here is stationary. Fluxes are positive
outward in erg cm⁻² s⁻¹. Face 1 is the origin. The linear equation for
intensity in units of 4πI/c has a constant reference B at 54.5 K.
Writing D = 4πI/c − B gives dD/ds = q − χD and zero incoming D. The
source q includes emission, line exchange, velocity work, scattering
and subtraction of χB, evaluated once on the saved state.

Solve separately for the contribution from illumination alone
(source −χB for D), and for emission alone with a dark boundary
(source q + χB for total intensity). Their sum gives the net flux.
All source terms including scattered light remain frozen. This
decomposition measures the direct effect of the boundary. It cannot
trace the origin of reprocessed photons or predict gas feedback.

| Face | Radius (cm) | Illumination alone | Fixed sources alone | Net |
|---:|---:|---:|---:|---:|
| 30 | 2.235 × 10¹² | −8.77 | 131,826,884 | 131,826,875 |
| 33 | 4.851 × 10¹² | −287.61 | 621,562,591 | 621,562,303 |
| 102 | 2.682 × 10²⁰ | −2.666 × 10⁻⁶ | 3.469 × 10⁻⁶ | 8.032 × 10⁻⁷ |

At face 33 removing just the external illumination would change the
flux by 0.46 parts per million. At the outer edge the same change
would more than quadruple this stationary flux. Even the illumination
column reports **net** flux, including light which passes through the
sphere. The gross incoming flux magnitude is 500.26. The stationary
outer flux differs markedly from the [time-dependent result](../README.md#how-much-escapes)
of 1.46 × 10⁻⁸. The stationary calculation has no light travel delay.

The independent integral follows full chords through shells of constant
q and χ. Within each projected annulus [a,b] use impact parameter squared
b² − (b² − a²)t² with Gauss–Legendre quadrature in t on [0,1]. At
radius R the weight for outward minus inward intensity is
(b² − a²)t/(2R²) in F/c. At face 33 orders 64 and 128 differ by less
than 4 × 10⁻⁷ in flux units. We restrict the internal comparison to
faces 30–37. This test does not certify the tiny differences between
opposing intensities deep inside the opaque core.

For a uniform unit sphere with radial optical depth τ and source
contrast S, direct integration gives surface F/c equal to
S[1 − 2(1 − (1 + x)exp(−x))/x²]/4 with x = 2τ. The reference checks
24 cases including absorption and thermal equilibrium. The Julia
checks give exactly zero flux and unit energy throughout a uniform
unit bath in thin, blended and opaque regimes. With negative contrast
the sphere absorbs radiation and the energy falls below B. Clipping
that deficit would supply unaccounted energy.

## Which resolution matters?

Compare the stationary integral with three discretizations of the
same material. Direct uses one volume-preserving mean half path per
ring. Control uses the solver's outgoing adjustment and shell
correction. Joint uses the [two-sided response](../interface/README.md).
For the last two, solve the stationary energy and flux equations,
including the separate momentum opacity and the slab resistance.
Eliminate shell energies at fixed pressure factors and iterate the
angular prediction. There is no radiation inertia, face velocity or
inherited angular history. The two opacities differ, so a discrepancy
with the reference can include a difference between the equations.

Lagging the full joint response failed to converge in 100 iterations
on the native grid. Including its affine dependence on face fluxes
in the linear system at fixed factors resolved that failure. All
60 cases reach a change no greater than one spacing of the largest
absolute F/c per shell along a radial path. The largest absolute
energy defect divided by the sum of absolute terms is 3.74 × 10⁻¹⁵
or less. The flux equation defect normalized by the larger adjacent
energy density is below 3.41 × 10⁻¹⁵. Direct has no separate flux
equation and records zero for that column.

Signed deviations from the order 128 result at face 33 in percent
on the original 101 shells are

| Rings per annulus | Direct | Control | Joint |
|---:|---:|---:|---:|
| 1 | +1.2365 | +1.3229 | +1.4906 |
| 2 | +0.3853 | +0.4782 | +0.6576 |
| 4 | +0.1083 | +0.1986 | +0.3762 |
| 8 | +0.0284 | +0.1184 | +0.2957 |
| 16 | +0.0072 | +0.0973 | +0.2746 |

The larger discrepancy is at face 30. Divide only shells 26–36 into
equal radial pieces with unchanged coefficients. Each new shell also
adds an annulus. The weight of the angular constraint changes with
optical depth per cell. At 16 rings per annulus the control gives

| Pieces per shell | Angular weight at 30 | Difference at 30 | Difference at 33 |
|---:|---:|---:|---:|
| 1 | 0 | −27.55% | +0.09735% |
| 2 | 0 | −5.65% | +0.07874% |
| 4 | 0.5765 | +2.51% | +0.00630% |
| 8 | 0.9601 | +0.28% | +0.00055% |

The sign change and shifting weights prevent a simple extrapolation.
These are sensitivities of a prescribed stationary problem. They
do not measure the error of the evolving cloud. Joint reduced
timestep sensitivity in the earlier replay but gives a larger static
discrepancy at face 33. Keep the production closure unchanged pending
a coupled spatial refinement test.

## Does angular resolution affect a coupled step?

Replay 4174.559706 s from step 1021 to the original step 1022 clock.
Only the subdivision of the stored radiation changes initially.
Flat copies each parent intensity. Shaped assigns a stationary
distribution within each parent, normalized to its stored mean for
each direction. Independent 90-digit sphere and cylinder volumes
recover the directional means within 5.5 × 10⁻¹⁶ fractionally.
The trace checks both stages against the angular history and sums
the fixed-frame flux with TR-BDF2 weights.

| Rings and start | Mean net flux at 33 | Newton | GMRES | IR time error |
|---|---:|---:|---:|---:|
| 1 original | 629,825,146 | 17 | 78 | 0.00148 |
| 2 shaped | 624,640,665 | 14 | 81 | 0.34395 |
| 4 shaped | 622,919,329 | 14 | 77 | 0.44587 |
| 2 flat | 624,650,360 | 15 | 70 | 0.33717 |
| 4 flat | 622,934,207 | 13 | 63 | 0.43654 |

All five accepted the step without retry. The maximum normalized
time error remained 0.60014 in the proton fraction in shell 19.
The IR contribution increased after redistribution. At four rings
the two starting distributions differ in flux by 0.0024% at face 33.
The largest temperature difference between the original and four
shaped rings is 0.000717 K in shell 32. One interval cannot establish
long-term convergence or speed. Shaped includes compilation and flat
runs second in the same process. Peak RSS is the process high-water
mark. No replay state feeds the continuous calculation.

## Reproduce

From this checkout use Bash, Python 3.12 with assertions and the HDF5
command line tools. The first block checks the archives and regenerates
the published tables. Keep its temporary paths for the second block.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/angular
w=$(mktemp -d)
for k in "$d" "$d/.." "$d/../.."; do (cd "$k" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$d/../../inputs.tar.xz" -C "$w" data/start
tar -xJf "$d/../refinement.tar.xz" -C "$w"
r="$w/data/start"
mkdir "$w/trials"
tar -xJf "$d/angles.tar.xz" -C "$w/trials"
python3 -B test/check_static_ir.py "$r" "$w" "$w/trials" "$w/check"
for x in "$w/check/"*.csv; do cmp "$x" "$d/${x##*/}"; done
```

To repeat the calculation use the [Julia 1.12.6 environment, checkout H
and v1 tables LIT](../../README.md#reproduction). H is the solver at
`d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb`. Timing and memory vary.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
j=(julia --project="$H" --startup-file=no --compiled-modules=existing -t1)
t=$(mktemp -d)
"${j[@]}" -O1 test/test_static_ir.jl "$r/config.toml"
"${j[@]}" -O1 test/ir_static_material.jl "$LIT" "$r" "$t/medium.csv"
"${j[@]}" -O1 test/ir_static_closure.jl "$t/medium.csv" "$r/config.toml" "$t/static.csv" 1,2,4,8 1,2,4,8,16
for k in medium static; do cmp "$t/$k.csv" "$w/trials/$k.csv"; done
mkdir "$t/control"
"${j[@]}" -O1 test/hot_background.jl --window "$LIT" "$r" "$w" "$t/control/surface.csv" 1021 1024
for k in surface bands faces; do cmp "$w/$k.csv" "$t/control/$k.csv"; done
for p in 2 4; do
    "${j[@]}" test/ir_accretion_angles.jl "$LIT" "$r" "$t" "$p" shaped flat
done
"${j[@]}" -O1 test/ir_accretion_fluxes.jl "$LIT" "$r" "$t"
python3 -B test/check_static_ir.py "$r" "$w" "$t" "$t/audit"
for file in "$w/trials/"[24]-*/*.h5; do
    h5diff -q "$file" "$t/${file#"$w/trials/"}"
done
for k in surface faces; do
    for file in "$w/trials/"[24]-*/"$k.csv"; do cmp "$file" "$t/${file#"$w/trials/"}"; done
done
```
