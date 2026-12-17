# Does the old intensity explain the inward drift at shell 33?

[Prescribed medium and all timesteps](frozen.tar.xz) · [First-step contributions](drift.csv)

Freeze Run 93 at step 194 and use the same 12,717.166902468085 s
interval as the [coupled refinements](../README.md). Evaluate the
IR extinction and source once with the solver. These include the
material, work and scattering terms evaluated at the starting state.
Use the same incident CMB bath and fixed radial grid. Hold all
coefficients fixed and omit the moment matching and gas update.
Repeat from two different histories, the actual saved intensities
and a stationary solution integrated at 256-bit precision along each
of the same chords. Its maximum scaled steady shell balance defect
is 1.51 × 10⁻¹⁶ rounded up.

The [coupled replay](coupled/README.md) finds smaller flux differences
with the one-segment reconstruction. They still grow on refinement.
The [two-segment test](fit/README.md) finds similar remaining drift.

## Prescribed results

Flux is the formal net power per area at the outer face of shell 33
in erg cm⁻² s⁻¹. Inward energy is the contribution to the shell volume
mean in erg cm⁻³, including half the bath. Here the initial state is
stationary. A timestep-independent solution would reproduce the first row.

| Steps | Native flux | Native inward energy | One-segment flux | Two-segment flux |
| ---: | ---: | ---: | ---: | ---: |
| Initial | 598805723 | 0.01468022 | 598805723 | 598805723 |
| 1 | 598711951 | 0.01469810 | 598805723 | 598805723 |
| 8 | 598084432 | 0.01481690 | 598805723 | 598805723 |
| 32 | 595985559 | 0.01521224 | 598805723 | 598805723 |

The native solution uses the old mean everywhere on each half chord.
The two [reconstructions](../../../../../../../z19-ion-secant/newton/infrared/faces/matching/through741/proposal/fit/README.md)
preserve the old mean while allowing spatial variation. All recorded
endpoint directional means remain nonnegative. Starting instead at the
checkpoint, the native eight-step result is 598084399, close to the
coupled 598086177. The two reconstructed values are 598805690 and
598805689. This fixed-source test establishes a spatial representation
error. It cannot validate the wave speed or the coupled trajectory.

## Independent attribution

For each ray compute lengths by annular intersection volumes and
integrate the stationary incident, exit and mean in decimal arithmetic.
For a half chord of length L let x = χL, y = L/(c Δt_stage), a = x + y,
t = exp(−a), w = (1 − t)/a. With incident I, source q and exact old
mean M, the native sweep uses S = (qL + yM)/a. Compare its exit
tI + (1 − t)S and mean wI + (1 − w)S with the stationary values.

Propagate those local differences to the inward mean of shell 33
using the linear response of each downstream chord. The exit and
mean respond to the old mean with coefficients (1 − t)y/a and
(1 − w)y/a. The BDF history multiplies the midpoint change by
2/[γ(2 − γ)]. The TR and BDF implicit durations are equal in
exact arithmetic. The checker works backward through both sweeps
and sums the contributions of each source shell, including propagation
via the first stage. Each row in drift.csv is for the **first** step
of its specified subdivision. The repeated observed value is the
total change for that subdivision's first step.

For the full step, shell 33 supplies +1.88043 × 10⁻⁵ erg cm⁻³,
shell 34 supplies −9.04517 × 10⁻⁷ and the total is
+1.78794 × 10⁻⁵. The entire sum agrees with the measured inward
change for each subdivision within 64 binary64 epsilons of the
initial inward energy, allowing for summing 33 annuli. This check
compares two fixed-source discretizations of the same angular mesh.

## Reproduction

Use the [parent setup](../README.md) and restore proposed195 first.
Keep the original J solver, one thread and the original line tables.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/pressure-precision/growth/acceleration/dissociation/newton/spacing/infrared
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/frozen.tar.xz" -C "$work"
python3 -B test/check_exchange_ir.py "$work/frozen" | cmp - "$d/drift.csv"
julia --startup-file=no -t1 --compiled-modules=existing --project="$J" -O1 \
    test/exchange_ir_stationary.jl "$work/proposed195/window" "$LIT" "$work/fresh-ir"
for f in medium history; do
    cmp "$work/frozen/$f.csv" "$work/fresh-ir/$f.csv"
done
```
