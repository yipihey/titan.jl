# Molecular ions and pressure at the mass crossing

The [finite-rate test](finite/README.md) recovers the pressure
sensitivity with conserved molecular ions and six evolving radiation
groups. Direct H₂⁺ continuum exchange remains unresolved.

**Run 99 is a diagnostic trajectory.** The [production rate replay](species.csv)
at step 1328 infers H₂⁺ consuming 56.259% of the central hydrogen nuclei
in addition to those already assigned. H₂⁺ minus H⁻ would supply another
45.864% of the tracked electron density in positive charge. The advancing
network uses these ions as trace intermediates. This is a breakdown of
that approximation. No extra mass is present in the conserved shells.

The [neutral balance](trace.csv) tells a different part of the story.
The H₂ fraction of hydrogen nuclei is 0.0295935554. Holding ion populations
and excess chemical potentials fixed gives 0.0295935694 at neutral
equilibrium. The local linear relaxation time of that channel is
4.88 × 10⁻¹⁴ s, compared with a 7429.48 s accepted step.
This conditional agreement does not verify the ion inventory.

## Pressure response

[Equilibrium states](cases.csv) · [Force comparisons](forces.csv)

At step 1328 the archived pressure is 9.62520 × 10¹¹ dyn cm⁻² in
shell 1. Each trial replaces the thermal pressure gradient on the
18 interior core faces. Radiation, turbulent pressure, velocities,
viscosity, masses and gravity stay fixed. Use the [parent weighting](../README.md#pressure-and-gravity)
for the net force moment divided by the magnitude of the gravity moment.
Positive is outward.

| Trial | Central K | H nuclei in H₂⁺ | Central pressure ratio | Net moment |
|---|---:|---:|---:|---:|
| Archived | 69,958 | untracked | 1 | +0.000147 |
| Equilibrium omitting molecular ions | 69,958 | 0 | 0.9999992 | +0.000146 |
| Conserved ions, kinetic oscillator | 71,263 | 31.73% | 0.91121 | −0.027905 |
| Conserved ions, lower bound-state sum | 72,300 | 11.91% | 1.00123 | −0.001129 |
| Conserved ions, upper bound-state sum | 72,564 | 12.61% | 1.00346 | −0.000542 |
| SCVH fixed energy, linear | 66,273 | — | 0.95078 | −0.054924 |
| SCVH fixed energy, cubic | 66,246 | — | 0.94945 | −0.059302 |
| SCVH fixed temperature, linear | 69,958 | — | 1.01998 | +0.016998 |

The two finite bound-state sums give an inward moment on all five
sampled profiles. The archived moment is positive on four. The
first interior face still accelerates outward in both bound-state
tests at 1328. Small central pressure shifts alone cannot establish
the direction of the whole core's response. These comparisons change
neither the checkpoints nor the time history.

The equilibrium diagnostic minimizes the [existing free energy with
dissolution](../../../../../../../../../../../primordial-cell/dissolution/README.md) at fixed density
and gas energy, relaxing H and He and holding D species fixed. It
recomputes thermal excitation in equilibrium. The native targets
include the original excitation corrections. Both energy evaluations
use the configured 302 neutral H₂ levels. The limiting sums for the
423 H₂⁺ levels bracket missing level contributions under the assumptions
of the [ion inventory calculation](../../../../../../../../../../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/ions/README.md).
They do not bracket the plasma pressure. The [SCVH comparison](../../../../../../../../../../../primordial-cell/scvh/README.md)
uses the v1 pure H and He tables, adding specific volumes and applying
the gas energy reference offset. It measures wider EOS sensitivity.

## Checks and next test

The replay matches the six native H₂ channels, net H₂ rate, H⁻ and
electron density in 505 cells. The 95 inner targets reproduce the
native pressure and gas energy exactly. For 380 constrained states
the verifier checks nuclei, charge, thermodynamic gradients and
independent pressure and energy evaluations. It retains the existing
10⁻¹¹ dimensionless equilibrium tolerance. Direct evaluation reproduces
all 90 archived pressure accelerations after rounding to Float32.

Before evolving this core for science, test a conservative finite-rate
ion inventory through the transition from trace to significant
abundances. Require consistent opacities and forces and check both
the dilute limit and the local equilibria here. Instantaneously
substituting a new pressure in a restart would break that test.

## Reproduction

Use the [Run 99 solver and tables](../../../README.md#reproduction) and
the original v1 SCVH95 tables in LIT. Set data to the directory containing
the two [H₂⁺ source files](../../../../../../../../../../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/ions/README.md).
The reader verifies both hashes. Run from the verification checkout.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
g=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/through1308/mass
w=$(mktemp -d)
(cd "$g" && shasum -a 256 -c inputs.sha256)
tar -xJf "$g/states.tar.xz" -C "$w"
python3 -B test/ion_levels.py "$data" "$w/levels.csv"
julia --project="$T" --startup-file=no --compiled-modules=existing -t1 \
  test/precision_chemistry.jl "$LIT" "$w/mass" "$w/levels.csv" "$w/results" 1308 1318 1327 1328 1330
python3 -B test/check_precision_chemistry.py "$w/mass" "$LIT" "$w/results" "$w/results"
for f in "$w/results/"*.csv; do cmp "$f" "$g/ions/${f##*/}"; done
```
