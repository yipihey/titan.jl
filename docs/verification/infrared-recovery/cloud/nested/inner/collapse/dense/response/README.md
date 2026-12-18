# Pressure response to HD dissociation during collapse

Run 100 step 439 to 440 spans **23.7657 days**. Removing the
[neutral reaction cycle](../README.md) at the existing exchange ratio
raises the central gas pressure by 0.88 parts per million in a fully
coupled replay. At the first movable face, pressure still opposes
infall and the velocity derivative stays negative. This experiment
finds little evidence that this one rate drives a central pressure
transient at this age. It tests just one interval.

[Pressure and motion](response.csv) · [Endpoint field differences](profiles.csv) ·
[Work and energy](work.csv) · [Trials and forces](trials.tar.xz) ·
[Checksums](inputs.sha256)

## What the replay measures

Both cases start with the same saved step 439 state. The control uses
the production rates at solver revision d8a19c71. The association
trial changes only the reverse collisional dissociation coefficient
of HD in a separate process. With K₂ = n(H)²/n(H₂), it sets
K_HD = K₂ k55/k54 in that term together with its derivatives.
The forward rates, direct exchange, other HD inverses, EOS, transport,
radiation, gravity, mesh and solver tolerances stay fixed. H₂ lines
and all coupled gas variables evolve in each trial. The original
neutral exchange ratio is itself inconsistent with the
[thermal reference](../../../../../../../z19-wide/three-body/hd-cycle/join/intersection/results/start/continuous/balance/README.md).
The test isolates a sensitivity. It cannot select a physical rate
or resolve the equilibrium discrepancy.

**Keep these trials out of the simulation lineage.** The process
override is recorded by the driver and branch manifest. Loading
a trial checkpoint alone would restore the original rates.

## Pressure, forces and timestep dependence

All four calculations land at the same two-word time. For each
quantity the first two columns are trial minus control at the end
of one full step or two half steps. The last column is the control
with two half steps minus the control with one step.

| Quantity and location | Full step | Half steps | Control refinement |
|---|---:|---:|---:|
| Central temperature (K) | +0.00201559 | +0.00201509 | −0.00369603 |
| Central gas pressure (dyn cm⁻²) | +0.000160585 | +0.000160560 | −0.00784136 |
| Central H₂ fraction | +1.35243 × 10⁻⁷ | +1.35274 × 10⁻⁷ | +2.29041 × 10⁻⁷ |
| Central HD fraction | +9.47173 × 10⁻⁸ | +9.47297 × 10⁻⁸ | +9.21989 × 10⁻⁸ |
| Velocity at face 37 (cm s⁻¹) | +0.009939 | +0.009829 | +1.428 |
| Pressure acceleration at face 37 (cm s⁻²) | +4.817 × 10⁻⁹ | +4.822 × 10⁻⁹ | −2.189 × 10⁻⁸ |

The central shift changes little on subdivision even though the
control pressure changes about 49 times more. In shell 42 the
temperature response falls from 0.001396 K to 0.001149 K, a change
of 18%. Two step sizes cannot establish temporal convergence.
In response.csv the control and association columns give the endpoints
using half steps. The change_refinement column measures how much the
trial minus control difference changes on subdivision. The index is
the one-based cell for thermodynamic variables or its outer face for
motion. H₂ counts hydrogen nuclei and HD counts deuterium nuclei.

For the control using half steps, at 1.612 × 10⁹ cm the pressure
acceleration is +9.787 × 10⁻⁷ cm s⁻² and gravity including the halo is
−1.050 × 10⁻⁶ cm s⁻². The velocity derivative at fixed radius is
−4.860 × 10⁻⁷ cm s⁻² and changes by +9.47 × 10⁻¹³ cm s⁻².
It includes momentum advection, viscosity, radiation and the dual
mass derivative. In particular, du/dt = (d(Mu)/dt − u dM/dt) / M.
The largest absolute shift in du/dt is +4.914 × 10⁻⁹ cm s⁻² at
face 37, at 1.766 × 10¹³ cm. The pressure term includes gas and
turbulence. The separate column differences the two contributions
before summing to check cancellation.

The full control reproduces the entire original checkpoint. A fresh
workspace used ten transfers in place of nine and one cache reuse.
All steps passed the original line closure and error checks without
retry. Each pair of half steps took 24 Newton and 201 GMRES iterations.
The two half-step runs used 31.8 and 32.9 wall seconds after compilation,
with process peak resident memory of 3.26 and 3.90 GB. First-step costs
include 68.7 and 168.9 s of Julia compilation. The experiment modifies
a method in memory and incurs extra compilation.

Escaped H₂ energy changes by 1.20 × 10⁻⁷ fractionally for half steps.
The absolute escaped minus held energy gap summed over those steps
is about 1.56 × 10⁻⁷ of escaped energy in both cases, and the
absolute ledger imbalance is about 1.85 × 10⁻⁷. The comparison does
not resolve a cooling change at this scale.

## Reproduce

Use Python 3.11+, h5dump, h5diff and the verification checkout. The
archive reuses the [dense collapse inputs](../README.md#reproduction).
The checks compare the full control to HDF5, reconstruct gravity on
all 100 interior faces at each endpoint from the gas and halo, and
verify all six control momentum fields against the explorer at Float32
precision. The force driver evaluates the instantaneous material and
momentum rows on the saved states using the original project. The test
changes only a chemistry source which does not enter those rows directly.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c inputs.sha256)
(cd "$d/response" && shasum -a 256 -c inputs.sha256)
tar -xJf "$d/samples.tar.xz" -C "$w"
tar -xJf "$d/response/trials.tar.xz" -C "$w"
slice="$w/data/cloud101"
python3 -B test/check_inner_response.py "$slice" "$w" "$w/forces" "$w/report"
for f in work profiles response; do cmp "$w/report/$f.csv" "$d/response/$f.csv"; done
```

To rebuild the trials use H and LIT from the parent report, Julia
1.12.6 and the same environment. Rebuilt wall times can differ.
Compare every dataset and attribute in the six saved states.

```bash
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
j=(julia --startup-file=no --project="$H" --compiled-modules=existing -t1)
t="$w/rebuilt"
mkdir "$t"
for c in control association; do
  "${j[@]}" test/inner_response.jl "$LIT" "$slice" "$t/$c" "$c" 1 2
  for f in 1/trial-440.h5 2/trial-440.h5 2/trial-441.h5; do
    h5diff -q "$w/$c/$f" "$t/$c/$f"
  done
done
"${j[@]}" -O0 test/inner_forces.jl "$LIT" "$slice" "$t/forces" \
  "$t"/{control,association}/{1/trial-440.h5,2/trial-441.h5}
python3 -B test/check_inner_response.py "$slice" "$t" "$t/forces" "$t/report"
for f in profiles response; do cmp "$w/report/$f.csv" "$t/report/$f.csv"; done
```
