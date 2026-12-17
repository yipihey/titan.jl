# Gravity and enclosed mass through Run 76 step 122

[History](history.csv) · [Two affected profiles](faces.csv) · [Data](forces.tar.xz)

This is the unmodified 100-shell continuation of Run 70. It uses the
original time-dependent infrared transport at solver revision 12000331.
The [parent guide](../README.md) describes the 1 and 3 Myr checkpoints.
Continue from the 3 Myr state with the same options, a 10 Myr time
target and 57 additional steps to reproduce the interval. This archive
contains the observed diagnostic prefix. It omits the duplicate source
tree. Extract it into a disposable analysis tree only.

At step 122 the center has T = 626.62 K and ρ = 4.350 × 10⁻¹⁵ g cm⁻³.
The first pressure and gravity accelerations are +2.443 × 10⁻¹² and
−2.538 × 10⁻¹² cm s⁻². The net including other terms is −5.111 × 10⁻¹³
cm s⁻². A large iteration count persists. Step 106 required 3,650
GMRES iterations. These measurements alone do not identify that cost.

The [step 134 replay](retry/README.md) examines a later spike in work
and traces a rejected Newton direction to the central LW energy balance.

## Two independent tests

On a fixed radial grid Titan solves for the enclosed mass m at faces
as well as the density ρ in shells. The mass row is the difference
of the neighbouring face masses minus ρV. A nonzero residual in that
row is possible at finite Newton accuracy. The momentum row uses m.
This makes it possible to check both the recorded force and the
self-consistency of its input mass.

- At each of the 99 interior faces of all 122 accepted steps, gravity
  reconstructed from the checkpoint m plus independently integrated
  dark matter rounds to the same Float32 value as the explorer.
- Replacing m by the compensated sum of shell masses changes that
  rounded result at face 39 of step 108 and nine faces of step 120.
  The largest absolute fractional mass discrepancy is 7.22 × 10⁻⁹
  at face 2 of step 120. It falls below 2.69 × 10⁻¹³ across the grid
  at step 121. The maximum absolute global mass residual relative
  to the initial mass plus inflow is 3.73 × 10⁻¹³ or less.
- At the two flagged steps the maximum absolute change in acceleration
  from substituting the density integral is 1.85 × 10⁻¹⁴ cm s⁻².
  It is below 3.86 × 10⁻⁸ of the magnitude of the reported net at
  every interior face of those two profiles. This is a local diagnostic
  at fixed state. It does not bound the effect of accumulated errors.

The default audit still stops on a density-based gravity discrepancy.
`--mass-closure` separately requires exact Float32 agreement using the
saved mass and reports mismatches from the density integral. No state,
solver tolerance or force term has been changed.

## Reproduction

Follow the parent guide through unpacking the 100-shell data. Keep its
`root` and `p` variables. Use a fresh extraction with no running writer.

```sh
set -eo pipefail
export PYTHONPATH=scripts
(cd "$p/forces" && shasum -a 256 -c archive.sha256)
tar -xf "$p/forces/forces.tar.xz" -C "$root"
python3 -B scripts/native_collapse.py --central --lw --mass-closure \
    "$root/z100" "$root/z100-1M" "$root/z100-3M" "$root/z100-collapse" \
    | cmp - "$p/forces/history.csv"
python3 -B test/check_cloud_gravity_detail.py "$root" | cmp - "$p/forces/faces.csv"
```
