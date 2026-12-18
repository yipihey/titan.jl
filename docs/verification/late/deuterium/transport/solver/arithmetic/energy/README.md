# Does a CMB floor help the cloud or the central energy balance?

Keep the incoming 54.5 K hemisphere and evolve the signed infrared
intensity relative to it. Run 99 has net outward IR flux at the
surface while the microwave background dominates its energy density.
At steps 1494–1502 the coldest gas is above 262 K. A lower limit at
54.5 K on gas temperature would be inactive in these states. A lower
limit on radiation energy would also be inactive at the sampled IR
quadrature points. Dropping transport would lose the signal of interest.

[Surface estimates](boundary.csv) · [Angular check](angular.csv) ·
[Run 99 energy](cloud.csv) · [Historical burning test](historical.csv) ·
[Stages and raw measurements](stages.tar.xz) · [Checksums](inputs.sha256)

## How much radiation leaves the cloud?

Use the [pinned Run 99 interval](../../../../../../infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/step1495/README.md).
Reconstruct the surface pressure from saved ray histories at nine
endpoints. Then replay step 1496 with the original proposal and with
two and four subdivisions of the same 3419.464762 s. The single step
reproduces the entire saved endpoint under h5diff. Each trial begins
at step 1495 with its own solver workspace. The final times agree
including the low clock word.

| Quantity | Result |
|---|---:|
| Inward gas speed | 2.94748 km/s |
| Incident IR flux magnitude | 500.2623 erg cm⁻² s⁻¹ |
| Fractional IR energy excess at the outer edge | 9.244 × 10⁻¹² |
| Net outward IR flux in the cloud frame | 1.4605 × 10⁻⁸ erg cm⁻² s⁻¹ |
| Net flux divided by incoming magnitude | 2.9195 × 10⁻¹¹ |
| Largest absolute discrepancy with ray integration across 14 stages | 7.13 × 10⁻¹⁸ erg cm⁻² s⁻¹ |
| Outer shell IR optical depth at the stages | 3.70 × 10⁻¹⁰ |

The net flux includes the comoving flux, advection, pressure work and
the band edge term. Reconstructing the angular history from each old
state and stage reproduces the recorded history exactly. The comparison
tests consistency of two evaluations within the same calculation.
It cannot establish the accuracy of the spatial or angular discretization,
or locate the emitting material. The centre to edge light time is
283.46 years. The separate H₂ line solve uses steady transfer.

The uniform bath carries zero net flux in the cloud frame. Titan
transports both signs of the departure, with zero incident departure.
An absorbing region can have a deficit. Repeating the [signed sphere
benchmark](../../../../../../infrared-recovery/cloud/transfer/precision/ledger/README.md#can-a-uniform-floor-replace-the-incident-field)
on the Run 99 solver reproduced all 45 cases and passed 406 checks.
Clipping the cool test sphere once would add 23.6% of the energy of
a uniform bath filling the sphere. This example is a prescribed test,
separate from the cloud. The [preceding retry](../../../../../../infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/step1495/README.md)
was associated with interior gas residuals in shells 18 and 20,
predominantly in the 0.7551–11.2 eV group. The absolute LW residual
was below 6.82 × 10⁻⁸ of the absolute gas residual on the failed first
corrections. The 11.2 eV LW threshold exceeds 2300 kT for this bath.
The direct Planck contribution rounds to zero in Float64. This does
not bound LW radiation from hotter sources. Preserve the coupled group
and test the interior gas correction before loosening any tolerances.

## What heats the central shells?

| Substeps | Shell 2 T (K) | IR energy leaving (erg) | Newton | GMRES | Wall time (s) |
|---:|---:|---:|---:|---:|---:|
| 1 | 76430.076728 | 4.51322506e37 | 10 | 50 | 107.2 |
| 2 | 76430.076875 | 4.51322537e37 | 16 | 86 | 54.0 |
| 4 | 76430.076910 | 4.51322552e37 | 32 | 162 | 100.1 |

The first measurement includes 72.7 s of compilation. The single
Julia process peaked at 3.35 GB RSS. Held H₂ losses integrated over
the whole cloud are 6.74972e39 erg on all three grids to the digits
shown. This separate loss has its own boundary budget.

The one-step change in shell 2 at fixed final mass is +9.252e36 erg.
Pressure work supplies +9.223e36 erg. Advection contributes +3.354e34 erg,
the continuum term −2.026e30 erg and the held H₂ term −2.521e24 erg.
The first interior face stays inward on all 14 stage samples. Its
first midpoint pressure and gravity accelerations are +81.878525 and
−81.878496 cm s⁻². Pressure includes turbulent pressure in the momentum
equation. These two terms alone do not determine the acceleration.
Even at four subdivisions the longest step spans 6.11 local sound
crossings of shell 2. The small temperature differences here do not
verify the response to an acoustic disturbance.

## Why is the old burning test more sensitive?

The [historical control](../README.md) starts with 1.117 MK in shell 1
and 4.731 MK in shell 2, an inner face at −0.704 cm and no H₂ line
levels. It is a numerical stress test outside the regular cloud lineage.
Over its first 1991.801920 s the largest change in the shell 2 budget
under refinement comes from advection. Energies below are in 10⁴¹ erg.

| Steps | T (MK) | Change | Advection | Pressure | Convection | Continuum | Left face reversals |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 3.873 | −1.463 | −2.504 | −1.040 | +1.621 | +0.460 | 5 |
| 32 | 3.427 | −2.527 | −3.753 | −1.164 | +1.694 | +0.697 | 10 |
| 64 | 3.315 | −2.844 | −4.182 | −1.242 | +1.816 | +0.764 | 16 |

The outward mass crossing from shell 1 into shell 2 grows from
3.50e26 to 6.25e26 g between the 16 and 64 step trials. It carries
lower specific energy than shell 2 initially had. That contribution
alone changes from −2.69e41 to −4.78e41 erg before reverse flow and
the right face are counted. Local nuclear heat stays below 6e36 erg.
Reversals count sign changes between consecutive quadrature velocities.
Finer sampling can expose more of them. The finest step still spans
up to 1.78 sound crossings of shell 2. Test shorter steps and spatial
refinement before interpreting this as physical oscillation.

## Reading the budgets

The archived stages use powers in erg/s, positive for heating, and
outward mass flux in g/s at both faces. For each shell fix e₀ to its
initial specific internal energy and subtract e₀ times continuity.
This replaces each advected energy by mass flux times (e_face − e₀).
Integrate stage powers with h times weight as stored, including the
TR contribution to the BDF history. The resulting change is
m_final (e_final − e₀). The reference differs across shells, so these
changes cannot be summed as global energy. Density and composition
also affect the relation between energy and temperature.

The combined equation eliminates direct gas–radiation exchange.
The radiation column includes the negative of group storage, transport
and work. H₂ is recorded separately from the held field actually used
in the solve. Add the combined residual and subtract e₀ times the mass
residual to recover the stored change. The largest budget gap relative
to gross integrated powers is below 3.4e−15. This tests bookkeeping.
The independently reconstructed gas residual can be large when group
exchange is poorly resolved. In the historical 32-step trial in
shell 29 its absolute integral exceeds 40 times the gross combined
powers, despite the small combined residual. The corresponding maximum
over sampled Run 99 shells and grids is 2.20e−4. This historical fixture
cannot validate the separate radiation and gas balances.

The historical column n labels the parent interval partition. The
steps column counts the actual accepted steps within the shorter
window. The cloud uses n subdivisions of one accepted step.
The dt_sound column is the maximum of Δt c_s / Δr at the sampled
stages. The reported reversal count excludes adjacent pairs with
zero velocity. The outward and inward columns refer to the left face
and retain the outward sign convention for mass flux.

## Reproduction

Run Bash at the verification root with Python 3.12, h5dump and h5diff.
The Python checks read both stages, validate the clocks, compare face
fluxes and pressure work, sum the held losses over all 101 cloud shells
and reconstruct the selected energy rows.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/late/deuterium/transport/solver/arithmetic/energy
g=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/step1495
w=$(mktemp -d)
for dir in "$d" "$d/.." "$g"; do (cd "$dir" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$g/window.tar.xz" -C "$w" window
tar -xJf "$d/../states.tar.xz" -C "$w"
tar -xJf "$d/stages.tar.xz" -C "$w"
python3 -B test/check_central_energy.py "$w" "$w/audit"
for x in "$w/audit/"*.csv; do cmp "$x" "$d/${x##*/}"; done
```

For regeneration use Julia 1.12.6 and clean instantiated solver trees
T at `d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb` and N at
`0db9254212b418d7c7093a24365c0016fb078801`. Set LIT to the v1 table
directory. The process-local probes check source hashes before
instrumentation. The parent reports give the original trajectory
commands. Runtime and allocation counters vary.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
cmp "$T/Manifest.toml" "$w/window/Manifest.toml"
cmp "$N/Manifest.toml" "$w/Manifest.toml"
jl=(julia --startup-file=no --compiled-modules=existing -t1)
r="$w/regenerated"
mkdir "$r"
ln -s "$w/window" "$r/window"
"${jl[@]}" --project="$T" test/check_signed_cmb.jl "$r/signed.csv"
cmp "$r/signed.csv" "$g/../../../../signed.csv"
"${jl[@]}" --project="$T" -O1 test/ir_surface_snapshot.jl "$w"/window/ck/ck_*.h5 >"$r/surface.csv"
"${jl[@]}" --project="$T" test/central_cloud_stages.jl "$LIT" "$w/window" "$r/cloud"
"${jl[@]}" --project="$T" -O1 test/central_energy.jl "$r" "$r/regular.csv" "$LIT"
"${jl[@]}" --project="$N" -O1 test/central_energy.jl "$w" "$r/burning.csv"
for name in surface infrared regular burning; do cmp "$w/$name.csv" "$r/$name.csv"; done
for n in 1 2 4; do
    cmp "$w/cloud/$n/held.csv" "$r/cloud/$n/held.csv"
    for file in "$r/cloud/$n/"*.h5; do h5diff -q "$file" "$w/cloud/$n/${file##*/}"; done
done
```
