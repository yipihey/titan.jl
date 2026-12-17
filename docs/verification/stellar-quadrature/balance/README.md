# Pressure support on nested stellar meshes

[Summary](summary.csv) · [Profiles and step histories](trials.tar.xz)

On the Newtonian supermassive star, doubling the grid resolution
approximately quarters the contraction in mass-weighted rms radius.
The first post-Newtonian gravity calculation retains about 1.07%
contraction. Neither reaches the historical central density threshold
of 1.5 by 15,000 s. These tests use the same initial polytrope for
both gravity prescriptions. They probe sensitivity to changing gravity
on a Newtonian initial model, without establishing a physical
instability boundary or stellar fate.

| Shells | Newtonian central density ratio | Newtonian rms contraction | Corrected gravity central density ratio | Corrected gravity rms contraction |
|---:|---:|---:|---:|---:|
| 50 | 1.01784 | 0.05856% | 1.07008 | 1.1253% |
| 100 | 1.00542 | 0.01465% | 1.05677 | 1.0799% |
| 200 | 1.00160 | 0.00367% | 1.05269 | 1.0685% |

For shell mass Δm between radii a and b, integrate r² over the uniform
density shell to get (3/5) Δm (b⁵ − a⁵)/(b³ − a³). The table uses one
minus the square root of the final to initial ratio of these sums.
The largest fractional change in enclosed mass on any sampled face
was 8.71 × 10⁻¹⁴. Mass is checked for monotonicity and the measured
drift is reported separately. All six trajectories used the same 11
durations. Time refinement remains open.

## What does the first face measure?

Use the outward force 4πr²(P_left − P_right) divided by the product
of gravitational acceleration and half the combined mass of the
adjacent shells. Each model starts with zero flux. The gas-only
force represents the instantaneous pressure support. Adding E/3
for radiation in each shell estimates support after flux adjustment
in the isotropic, optically thick limit. For corrected gravity use
that same pressure moment in the solver's gravity factor. Both
comparisons exclude the free outer face.

For nearly constant central density ρ, hydrostatic equilibrium gives
P(r) ≈ P(0) − (2π/3)Gρ²r². With midpoint pressures on a uniform mesh
of spacing h, the pressure difference across face i is proportional
to 2i h². The dual mass is 4πρ h³(i² + 1/3). The Newtonian support
ratio therefore approaches i²/(i² + 1/3). At the first face this
gives 0.75 even for an equilibrium continuum profile. Absolute
acceleration there decreases with h. At a fixed fraction of the
grid radius the relative deficit also decreases.

The measured thick-limit first-face ratios are 0.75166, 0.75040 and
0.75002 for the Newtonian star. At 10% of the grid radius they are
0.99025, 0.99755 and 0.99939. Gas alone gives just 0.0169 at the
first face on the 100-shell mesh. The carbon-oxygen core at the
same resolution gives 0.2549 from gas and 0.7504 with isotropic
radiation. It is included as a single comparison at 3 s. These
initial force ratios do not quantify time-dependent radiation inertia.

## Reproduction

Run in the verification checkout. Set J to a precompiled clean
`c65077b5` solver. The Python check compares the 100-shell results
with the original benchmark output and checks both words of the
clock on every step.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/stellar-quadrature/balance
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/trials.tar.xz" -C "$w"
python3 -B test/check_stellar_balance.py "$w" "$w/result.csv"
cmp "$p/summary.csv" "$w/result.csv"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export OMP_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
fresh=$(mktemp -d)
for model in sms gr co; do
    for n in 50 100 200; do
        if [ "$model" = co ] && [ "$n" != 100 ]; then continue; fi
        julia --project="$J" --startup-file=no --compiled-modules=existing -t1 \
          test/stellar_balance.jl "$model" "$n" 1 "$fresh/$model-$n-1"
    done
done
python3 -B test/check_stellar_balance.py "$fresh" "$fresh/result.csv"
cmp "$p/summary.csv" "$fresh/result.csv"
```
