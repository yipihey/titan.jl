# Run 80 stops with an unresolved central sphere

[History](history.csv) · [Central rates](central.csv) · [Shell rates](energy.csv) · [First face](gravity.csv) · [Archive](centre.tar.xz)

Run 80 continues Run 79 on the original fixed 71-shell mesh. The
origin is at zero and the first sphere extends to 53.8559 solar radii.
The combined history has 190 accepted steps through 4,351,421.23 yr,
46,841 GMRES iterations and 2,729 s of recorded step time, excluding
the failed attempt. Run 80 reported a peak RSS of 3.29 GB. Step 190
lasted 2,931.5 s. The next attempt fell below the minimum of 0.0001 s
at 0.0000873654 s. The archive includes the failure record. There is
no accepted step 191 and no physical endpoint here.

## What drains the central energy?

The gravity work correction dominates the late central cooling.
The first shell becomes much denser than the next one. The gravitational
force acts on the velocity at their shared face, while mass advects
across it using the outer donor. As this contrast rises, the discrete
binding energy released by inflow falls far short of the kinetic power
assigned by the force. The conservative correction takes the difference
from internal energy. Global energy closure alone cannot certify the
local thermal history.

| Step | Central K | Density ratio 1/2 | Central Jeans length / shell width | Binding / kinetic power |
| ---: | ---: | ---: | ---: | ---: |
| 155 | 2148 | 1.17 | 6.72 | 0.614 |
| 165 | 2568 | 9.10 | 1.55 | 0.0994 |
| 182 | 495 | 22.85 | 0.520 | 0.0347 |
| 190 | 133 | 23.37 | 0.269 | 0.0337 |

Here the length is the local sound speed times √(π / Gρ). At step
190 shell 2 remains at 2078 K. At the origin both radius and mass
flux are exactly zero. The recorded subnormal velocities there are
retained in the diagnostic.

Index faces from 1 at the origin. Let M be half the sum of the
first two shell masses, u the outward velocity at face 2 and g the
positive inward acceleration including the static halo. For mass flux
F positive outward, the rate of binding energy release is B = −F ΔΦ.
For the discrete potential on these fixed faces,

    ΔΦ = (Φhalo(r₃) − Φhalo(0))/2 + G (M/r₂ − m₃/(2 r₃))

where m₃ is gas mass enclosed at face 3. The kinetic power is
K = −M u g. The solver distributes (B − K)/(2 M) equally per unit
mass over both shells. At step 190 B is 1.053 × 10³⁶ erg/s and K
is 3.128 × 10³⁷ erg/s.

| Central term at step 190 | erg g⁻¹ s⁻¹ |
| --- | ---: |
| Gravity correction | −350446 |
| Pressure work | +7167 |
| Internal energy advection | +13682 |
| Kinetic advection correction | +66586 |
| Continuum exchange | +441 |
| H₂ lines | +4 |
| Net | −262566 |

These are instantaneous rates at accepted states. Already at step
164 gravity contributes −67998 against +65477 from compression.
Across steps 155–190 the independent gravity calculation agrees
with the assembled operator within 5.83 × 10⁻¹¹ erg g⁻¹ s⁻¹. The
remaining unexplained rate after accounting for kinetic advection
and nuclear sources stays below 4.23 × 10⁻¹⁰ in the same units.
This check identifies the dominant sink on this mesh. It supplies
neither a time integral nor a diagnosis of the last Newton rejection.
Test spatial refinement and consistency of force and transport before
interpreting late chemistry. Removing the correction would break the
energy budget.

## Repeat the audit

Use the [parent instructions](../README.md) for the solver revision,
dependencies, tables, single-thread environment and extraction through
Run 79. The source in Run 80 matched the archived Run 77 copy byte
for byte and is stored only once. For a fresh evolution the last
branch command in the parent guide is expected to fail after step 190.

```sh
set -eo pipefail
export PYTHONPATH=scripts
here="$p/matched/centre"
(cd "$here" && shasum -a 256 -c archive.sha256)
tar -xf "$here/centre.tar.xz" -C "$root"
run="$root/matched/z71-collapse"
python3 -B scripts/native_collapse.py --central --lw --mass-closure \
    "$root"/matched/{z71,z71-1M,z71-3M,z71-collapse} | cmp - "$here/history.csv"
out=$(mktemp -d)
julia --startup-file=no --project="$M" --compiled-modules=existing -t1 \
    test/native_gravity_work.jl "$LIT" "$run" "$out/centre"
cmp "$out/centre/energy.csv" "$here/energy.csv"
cmp "$out/centre/gravity.csv" "$here/gravity.csv"
python3 -B test/check_native_gravity_work.py "$run" "$here/history.csv" \
    "$out/centre" | cmp - "$here/central.csv"
```
