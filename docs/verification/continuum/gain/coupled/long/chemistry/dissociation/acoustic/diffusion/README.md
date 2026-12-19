# Does turbulent diffusion conserve turbulent energy?

At each of 68 pilot checkpoints the speed equation predicts a net
gain of **6.37–7.00 × 10²⁷ erg/s** from diffusion alone. The flux
divergence in the energy exchange sums to zero over the same grid.
This inconsistency can transfer energy between the gas and turbulence
while their combined budget closes. It is an instantaneous diagnostic.
Integrating it over the pilot as a correction would change the state
without solving the equations.

The [original](base/totals.csv) and [trial](trial/totals.csv) replays
hold the gas, velocity, radiation, chemistry and transport coefficients
fixed at steps 310–377. Each evaluates the spatial operator with no
time increment, advection, pressure work, buoyancy or drag. We retain
the complete 100-shell grid, including the two fixed endpoints.

For dual mass M and speed w, define P = 2 M w (dw/dt) from diffusion,
and D as the signed outward diffusive power at each shell centre. The
local discrepancy is P + D_outer − D_inner, with zero exterior powers.
Normalize the sum of its absolute values by Σ|P| + 2Σ|D|. Each D
contributes at two adjacent nodes. This ratio measures consistency
within turbulent diffusion alone. The rest of the energy budget is
excluded from the denominator.

| Measure across the 68 states | Pilot 601792e | Trial c4436d2 |
|---|---:|---:|
| Normalized absolute discrepancy | 0.4568–0.4880 | 4.87e−18–7.94e−17 |
| Largest absolute net P divided by the same scale | 0.10288 | 4.59e−17 |
| Largest magnitude of D next to the central node (erg/s) | 2.386e8 | 0 |

## Why the two equations differ

The v1 convection notes at 6e912d8 and the pilot evolve w. In the
continuum, multiplying the diffusion term in the w equation by 2w
gives the divergence of the diffusive flux of w², per unit mass.
The pilot discretizes one part as an area-weighted divergence and
adds the mean of the squared gradients multiplied by α_t ℓ at the
node. The second part lacks the area, density, spacing and mixing
length weights of the first. The separate energy equation uses an
arithmetic mean speed times the gradient of w². Those three formulas
do not satisfy a discrete product rule.

In the trial, let K = α_t A ρ ℓ / Δr use the same shell-centre
quantities in both equations. For nonnegative left and right speeds
u and v, the harmonic speed gives the following signed power.

    H = K (v − u)
    D = −K [2uv / (u + v)] (v² − u²) = −2uv H
    M_left  du/dt =  v H
    M_right dv/dt = −u H

This pairing recovers the original speed stencil for a uniform planar
mesh with constant coefficients. It also keeps the interior tendency
finite and positive for a resting node next to a moving one. The
implementation uses the products after cancellation throughout,
including when both speeds vanish. A boundary held at w = 0 then
exchanges zero diffusive power with its neighbour. This changes the
discrete treatment near a sharp front or boundary. Its influence on
overshoot and grid convergence needs a coupled test. The new identity
applies to a spatial derivative. A finite update of w² also depends on
the time integrator.

The [finite-step tests](time/README.md) separate the effects of
diffusion, drag and time integration. The original drag row converged
at first order. The midpoint trial also exposed sensitivity to steps
longer than the local relaxation time.

## How much does the first interior speed change?

The table gives the instantaneous contribution to dw/dt in cm/s²
at the first interior node. The [local term](../balance.csv) includes
buoyancy and drag. See the [original](base/diffusion.csv) and
[trial](trial/diffusion.csv) records for every sampled face.

| Step | Pilot diffusion | Trial diffusion | Local term |
|---:|---:|---:|---:|
| 310 | +1.6060e−7 | +9.2857e−8 | −1.6036e−7 |
| 320 | +1.7783e−7 | +1.0361e−7 | −1.6424e−7 |
| 324 | +2.3162e−7 | +1.5644e−7 | −1.6105e−7 |
| 350 | +8.5439e−7 | +7.9740e−7 | −1.3073e−7 |
| 377 | +8.5547e−7 | +7.9853e−7 | −1.3075e−7 |

At step 310 the original diffusion almost cancels local drag. The
trial decreases this diffusion contribution by 42.2%. At 377 the
reduction is 6.66%. Only one of the 408 diffusion accelerations
reversed sign, at the second interior node at step 338. At these
fixed speeds the convective heat flux agrees exactly on all samples.
The effect on the [rapid central heating](../README.md) remains open.

In diffusion.csv the two edge columns give D at the inner and outer
edges of a dual volume, both positive outward. P, D and gap are in
erg/s. The flux column gives the convective heat flux in erg cm⁻² s⁻¹.
The units of w are cm/s. The domain totals include faces outside the
six recorded in detail.

## Independent checks

The trial passed all 48 diffusion assertions and all 360 smoke checks
including those assertions. Running the same diffusion test on
b37ca3b gave 17 passes and 31 failures. Some assertions deliberately
specify the new boundary and averaging convention. The local and
global power identities are independent of that particular choice.

On a stretched spherical grid, use w = r²(1−r)², ρ = 1+r² and
ℓ = 1+r for 0 ≤ r ≤ 1. Differentiate the continuum power directly.
The table gives the dual-mass-weighted sum of absolute acceleration
errors in these dimensionless test units. Both versions approach
second order. The trial has larger errors for this profile.

| Shells | Original | Trial |
|---:|---:|---:|
| 32 | 1.0754e−2 | 1.2047e−2 |
| 64 | 3.1492e−3 | 3.5877e−3 |
| 128 | 8.4910e−4 | 9.7422e−4 |
| 256 | 2.2144e−4 | 2.5330e−4 |
| 512 | 5.6533e−5 | 6.4553e−5 |

### Driver and continuation checks

On c4436d2 the managed workflow passed 17 continuation checks and
21 time and error-bound checks. Integration passed 746 explorer and
32 signed chemistry checks. The solver passed 12,309 checks. All 184
production checks passed. This revision predates the
[additional active convection restart](../restart/README.md).
The [two-step driver check](driver.csv) reached 5e6 s without
rejecting a trial on 12 zones with analytic cooling. Use the
[pressure trial instructions](../thermal/phase/README.md) with
checkout c4436d2, omitting the standalone derivative suite.
Exclude validation wall times because tests were paused for diagnostics.

## Reproduction

Use analysis 83466f8, the [pilot](../../../../README.md) RUN,
SOLVER 601792e, TRIAL c4436d2 and its parent BEFORE b37ca3b.
HERE is this directory. Use Julia 1.12.6 with one thread, BLAS
limited to one thread, Python 3.11+, h5dump and a fresh OUT.
The negative control on BEFORE is expected to fail.

```sh
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$BEFORE" \
  "$TRIAL/test/test_tdc_diffusion.jl"
```

```sh
mkdir "$OUT"
for name in base trial; do
  project="$SOLVER"
  if [ "$name" = trial ]; then project="$TRIAL"; fi
  julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$project" \
    scripts/cloud_eddy_diffusion.jl "$RUN" "$HERE/../../../../prefix.sha256" \
    "$OUT/$name" 310 377 6
  for table in diffusion totals; do
    cmp "$OUT/$name/$table.csv" "$HERE/$name/$table.csv" || exit 1
  done
done
python3 -B test/check_cloud_diffusion.py "$HERE/.." "$OUT/base" "$OUT/trial" "$RUN"
```

The Python check uses 60 decimal digits to evaluate the harmonic mean
and gradient of w² separately, using the archived mixing lengths and
checkpoint geometry, densities and speeds. The maximum relative
difference of nonzero powers was 6.67e−16. It also compares the old
diffusion tendencies with the [earlier replay](../../face/parcels.csv)
where available. The allowance of 16 Float64 machine epsilons covers
the different orders of products, subtraction and division. Near
cancellation the check uses the sum of magnitudes of the inputs.
