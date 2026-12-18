# Why does the flux at face 33 change with timestep?

The last adjustment to the stored infrared rays explains most of
the [observed change](../flux_refinement.csv) in the comoving flux.
Using total intensity instead of intensity relative to the CMB changes
the result by less than 2.4 × 10⁻⁷ erg cm⁻² s⁻¹ at this face. Keep the
incoming CMB and transport the signed departure from it.

The [two-sided interface experiment](interface/README.md) applies the
correction to incoming beams on both sides of each face and measures
the effect on equilibrium, pulse arrival and a coupled replay.

These tests use the [experimental replays](../README.md) from Run 99
step 1551 to the physical clock of step 1556. They cover 21,587.55 s.
All 14 endpoints reproduced exactly, including the controller and ray
histories. Only the first checkpoint belongs to the managed trajectory
in these comparisons. The 28 intermediate and endpoint solves sample
three schedules with identical initial conditions and final time.

[Archive](stages.tar.xz) · [Checksums](inputs.sha256) ·
[Surface](surface.csv) · [Sensitivity](sensitivity.csv) ·
[Starting correction](seed.csv) · [Stage contributions](terms.csv) ·
[Differences](differences.csv)

## How much light comes out?

The outermost shell has IR optical depth 3.70 × 10⁻¹⁰. In the fixed
cloud frame the inward hemisphere supplies 500.2623 erg cm⁻² s⁻¹.
The outward hemisphere exceeds it by **1.461 × 10⁻⁸ erg cm⁻² s⁻¹**.
The gas flows inward at 2.94748 km/s. Its comoving flux of +0.02623
almost cancels the advection and pressure work terms. The net flux
from the energy equation agrees with the ray sum within 6.25 × 10⁻¹⁸
erg cm⁻² s⁻¹. The minimum IR energy density over all sampled shells
and stages exceeds the bath by 9.24 × 10⁻¹² in fractional terms.

The isotropic part has zero net flux. Titan subtracts its intensity B
from the ray history, sets incoming contrast to zero and subtracts χB
from the source. It restores B when computing total intensity and
pressure. This preserves absorption of the incident light. A floor on
energy would be inactive at these samples. Clipping a negative contrast
in absorbing gas would supply energy without a corresponding loss.
See the [signed absorption and boundary tests](../../infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/README.md).
The 283 year light crossing time limits what recent emission can reach
the surface. This measurement does not locate the sources of the excess.

Two fixed-state checks separate the numerical convention from the
incident light itself. Each repeats the angular sweep and outgoing
intensity matching with the accepted material, velocities and radiation
moments. Neither changes any subsequent stage.

* **Absolute intensity** restores B to every old ray, adds χB to the
  source, and sends B inward. The maximum difference in surface flux
  is 1.35 × 10⁻¹⁴ erg cm⁻² s⁻¹. Using signed contrast gives better
  precision on this small difference between hemispheres.
* **Dark boundary** removes only the incoming light for that sweep.
  The increase in net surface flux equals the missing incoming
  hemisphere within 1.71 × 10⁻¹³ erg cm⁻² s⁻¹. The immediate change in
  the weighted flux at face 33 stays below 1.20 × 10⁻⁷ erg cm⁻² s⁻¹.
  This does not simulate a cloud evolved without the CMB.

## Which term changes?

Face 33 lies at 4.85139 × 10¹² cm. The adjacent shells start at
1.21 × 10⁶ and 8.15 × 10⁵ times the bath energy. The pair optical
depth is 0.1880–0.1885. The angular weight w is 0.99186–0.99196.
Titan blends the ray constraint with the radiation momentum equation.
In flux units the assembled residual is

    R = (1 − w)(I − G + τF) + w(L − A)

F is the comoving moment flux. I and G are the time and pressure
gradient terms multiplied by the face mass times c divided by area.
τ multiplies F in the momentum equation and uses its own opacity.
L is the transported flux including advection and work, A the matched
angular flux before the final energy adjustment. Set D = w + (1 − w)τ.
The check reconstructs each row at faces 26–40 and rewrites it as

    F = [(1 − w)(G − I) − w(L − F) + R + wA] / D

At each solve split A into three parts. First take a stationary sweep
S with implicit length equal to the outer radius divided by machine
epsilon. Doubling that length leaves the weighted flux unchanged at
all sampled faces. Then recover U by removing the latest energy
adjustment from the input ray history at the actual timestep.
The three terms are S, U − S and A − U. All are multiplied by w/D.

| Contribution to mean flux, finer minus coarser (erg cm⁻² s⁻¹) | 2 → 4 steps | 4 → 8 steps |
|---|---:|---:|
| Pressure gradient | −290.0 | −557.4 |
| Inertia | −0.45 | −0.75 |
| Frame conversion | −1.65 | −2.58 |
| Stationary sweep | −1,778.4 | −3,360.1 |
| Other history and finite timestep | +698.9 | +2,535.5 |
| Last energy adjustment | **+21,092.1** | **+36,722.7** |
| Assembled residual | < 0.00001 in magnitude | < 0.00001 in magnitude |
| Total | **+19,720.5** | **+35,337.4** |

The total on the right is 5.65 × 10⁻⁵ of the finer peak. The difference
in the last adjustment exceeds that total because other terms partially
cancel it. Repeating the removal in shell 32 alone gives +43,184.
This last number is a separate sensitivity, as are the columns for
outgoing gains, halving the implicit length with and without the
adjustment, and both boundary tests. None should be added to the table.

## Scope of the history experiment

The solver rescales the ray means in each shell so their integrated
energy follows the flux used by the energy equation. At the initial
checkpoint, replay step 1551 from 1550 to recover that exact correction,
verify the resulting state and hash the ray history. Undo the rescaling
using the stored shift divided by the post-adjustment total mean.
Testing this inverse on 28 available pre-adjustment fields gives a
maximum error below 10⁻¹⁸ in units of B plus absolute ray contrast.

For later steps use the pre-adjustment ray arrays directly. For the
second stage, form the extrapolated history from both the unadjusted
previous endpoint and the unadjusted first-stage mean. Earlier and
indirect changes remain in the accepted solutions. The diagnostic
omits the removed energy and holds the moment terms fixed. It gives
an attribution conditional on this order of operations. It cannot
predict a new coupled trajectory.

Simply discarding the adjustment would break energy accounting.
A replacement must return the stationary flux and pass both the
pulse propagation and transparent release checks in the
[earlier history trials](../../infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/step1397/transport/projection/tracked/README.md).
No solver change has been made here.

## Reproduce

Run from the verification root with Bash, Python 3.12 and h5dump.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/continuum-work/face
w=$(mktemp -d)
mkdir "$w/ir"
(cd "$d" && shasum -a 256 -c inputs.sha256)
(cd "$d/.." && shasum -a 256 -c inputs.sha256)
tar -xJf "$d/../replays.tar.xz" -C "$w"
tar -xJf "$d/stages.tar.xz" -C "$w/ir"
python3 -B test/check_ir_face_balance.py "$w" "$w/ir" "$w/audit"
for x in "$w/audit/"*.csv; do cmp "$x" "$d/${x##*/}"; done
cmp "$d/flux_refinement.csv" "$d/../flux_refinement.csv"
```

To regenerate from the parent replays and the two seed checkpoints,
use Julia 1.12.6, h5diff and clean instantiated solver checkouts.
Set T to the managed version d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb,
N to the experimental version 0db9254212b418d7c7093a24365c0016fb078801
and LIT to the v1 table directory used by the parent replay.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
cmp "$N/Manifest.toml" "$w/window/Manifest.toml"
cmp "$T/Manifest.toml" "$w/window/Manifest.toml"
r="$w/new"
mkdir "$r"
jl=(julia --startup-file=no --compiled-modules=existing -t1)
"${jl[@]}" --project="$T" test/capture_ir_projection.jl "$LIT" "$w/ir/source" "$r/seed" 1551
"${jl[@]}" --project="$N" test/replay_ir_stages.jl "$LIT" "$w" "$r" 1551 1556 1 2
"${jl[@]}" --project="$N" test/replay_ir_stages.jl "$LIT" "$w" "$r" 1551 1556 4
"${jl[@]}" --project="$N" -O1 test/ir_face_balance.jl "$LIT" "$w" "$r" "$r/seed/projection-1551.h5" "$r/flux.csv" 1551 1556
for x in flux.csv flux.csv.surface.csv; do cmp "$r/$x" "$w/ir/$x"; done
(cd "$w/ir"
for x in seed/projection-1551.h5 {adaptive,grid2,grid4}/tr-*.h5; do
    h5diff -q "$x" "$r/$x"
done)
```
