# A finite-time test of the chemical response

Can a temperature perturbation in the low-density cloud sustain the
negative in-phase gas heat capacity found in the [turnover analysis](../)?
Here the temperature forcing starts when the calculation starts. We
follow chemical perturbations over the actual elapsed times, 1370.415 yr
in all. This gives a causal comparison with the periodic response.

**Results.** With the original reaction rates, the periodic isobaric
enthalpy derivative is negative in 90 of 138 shell samples. With the
[paired cold H⁻ rates](../detachment/) it is negative in 130 of 138.
With either rate set, the finite response stays positive at all samples
for both a constant offset and a linear ramp. The [comparison](check.csv)
uses identical background states. All heat capacities and enthalpy
derivatives below are in erg g⁻¹ K⁻¹.

| Shell and step | Rates | Periodic | Fixed composition | Constant offset | Ramp |
|---|---|---:|---:|---:|---:|
| 83 at 69 | Original | 1.895e12 | 1.151e8 | 3.499e12 | 3.486e12 |
| 83 at 69 | Paired | −4.847e8 | 1.151e8 | 1.387e8 | 1.342e8 |
| 84 at 69 | Paired | 1.724e8 | 1.677e8 | 1.677e8 | 1.677e8 |

In [shell 84](paired/response.csv) the largest departure from fixed
composition is 0.102%. In shell 83 the original H₂ term alone reaches
3.499e12 for the constant offset at the last sample. With paired rates
its contribution falls to 7078. The H⁺ term now contributes 2.358e7,
explaining almost all of the 20.5% excess over fixed composition.
The species columns use the enthalpy derivative after eliminating
density, including each species' contribution to pressure work.

## Construction

Use the local six-species rate Jacobian at each saved state including
step zero. Retain the background radiation in the rate evaluation and
use the gas alone in the pressure constraint. The [local radiation
study](../wave/) separately tests the radiation temperature derivative.
Let θ = δT/T and x be the vector of abundance differences from the
unperturbed history. At fixed gas pressure,

    δρ = −(P_T T θ + P_x x) / P_ρ
    dx/dt = S_ρ δρ + S_T T θ + S_x x = J x + b θ
    δh = (e_ρ − P/ρ²) δρ + e_T T θ + e_x x

Here e is the specific internal energy and S the vector of reaction
rates. The initial x is zero. For a constant fractional temperature
offset θ is one throughout in derivative units. For the ramp θ grows
linearly from zero. At each endpoint normalize x and δh by the current
θ. The output finite is δh/(T θ), delta is −δρ/(ρ θ), and h2 is
δx_H₂/θ. Values are linear derivatives, with no finite change applied
to a checkpoint.

Interpolate J and b linearly between saved times. Within each
subinterval evaluate them at the midpoint, and propagate x with a
block matrix exponential that includes the exact constant and ramp
forcing at those coefficients. This also works for singular J.
The calculation uses 256-bit arithmetic on the Float64 derivatives,
scaling the matrix to infinity norm ≤ 1/4 before a degree 24 Taylor
expansion and repeated squaring. Tests cover a conserved species sum,
a known linear history, vanishing rates and relaxation over 10¹⁸
decay times. Independently, the reduced periodic solve reproduces
the full pressure-constrained solve at Float64 precision. The frozen
limit agrees with the solver to 2.01e−16 relative.

The reported response uses four subintervals per saved step. Columns
e12 and e24 measure the change upon doubling from one and two,
normalized by the larger of the fixed-composition and final absolute
responses. Maxima fall from 1.48e−3 to 3.70e−4 for the original rates
and from 7.20e−6 to 1.80e−6 for the paired rates. This tests quadrature
on the interpolated Jacobian. It cannot detect missing physical
variation between saved points.

## Scope

This is a forced local response on two fixed Eulerian shells. It
omits advection of perturbations, mixing, radiation perturbations and
pressure propagation. The actual acoustic crossing time over the initial
shell-centre separation is about 60,000 yr using the shell 83 sound
speed, far longer than the forcing interval. Instantaneous pressure
balance is a diagnostic constraint. The paired-rate comparison uses
states already contaminated by the original cold chemistry. Neither
history specifies a parcel lifetime, nor justifies a frequency floor
or a global frozen-composition prescription. A negative periodic
response alone does not establish a thermodynamic instability.

## Reproduction

Set HERE to this directory, OUT to a new directory, OLD to
5f07fbdb853a6bb066cceea646afd9d338e7360a and NEW to
b0a6fed648c361d5e8af2ed5c9143129ec2114c0, using the corresponding
solver checkouts and Run 36 manifest. Run from the analysis tree.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_THREADS=1
mkdir "$OUT"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$OLD" test/test_cloud_finite.jl
for name in original paired; do
    solver="$OLD"
    if [ "$name" = paired ]; then solver="$NEW"; fi
    julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$solver" \
        scripts/cloud_finite.jl "$RUN36" "$HERE/../../history/prefix.sha256" "$OUT/$name" 69 83
    for f in material response; do cmp "$OUT/$name/$f.csv" "$HERE/$name/$f.csv"; done
done
python3 -B test/check_cloud_finite.py "$HERE/.." "$OUT" > "$OUT/check.csv"
cmp "$OUT/check.csv" "$HERE/check.csv"
```
