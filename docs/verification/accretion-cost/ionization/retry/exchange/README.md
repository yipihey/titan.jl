# How much does a large continuum residual move the radiation?

The [atomic line analysis](atomic/README.md) separates photon occupations,
level populations and arithmetic in the sensitive group 2 response.

The [second correction](../README.md) took 108 linear iterations
over 13,543.96 s. The largest local ratio in the explorer was 0.831.
In this experiment the ratio is large because absorption is extremely
fast and because an atomic line term changes on the scale of the last
bit of the group energy. A further unconstrained diagonal update would
fail the gas test in the intermediate stage.

[Stage powers](bands.csv) · [Local response](response.csv) ·
[Term changes](material.csv) · [Work](work.csv) · [Timing](timing.csv) ·
[State](profiles.csv) · [IR flux](flux.csv) · [Peak changes](peak.csv) ·
[Archive](replay.tar.xz) · [Checksums](inputs.sha256)

## Which equation matters?

Start at Run 100 step 1143 and finish at the clock of step 1146.
Use one, two and four subdivisions of the rejected original proposal.
The observer verifies that it captures the same two arrays as the
accepted TR-BDF2 energy ledger. Rebuilding the gross and signed sums,
central IR term, peak ratios, zones and groups from all 8,484 shell
and group rows reproduces all seven step records. The first two
schedules reproduce the original second-correction endpoints and
stage fluxes exactly. A restart from the first half also matches.

| Parts | GMRES | Peak time estimate | Largest local ratio | Peak shell | Sum of absolute continuum defects (erg) |
|---:|---:|---:|---:|---:|---:|
| 1 | 108 | 0.3411 | 0.831 | 18 | 3.46 × 10³⁷ |
| 2 | 110 | 0.0856 | 0.460 | 17 | 4.29 × 10³⁷ |
| 4 | 203 | 0.0214 | 1.200 | 16 | 1.60 × 10³⁸ |

The local ratio integrates absolute continuum residuals across stages
and groups, divided by the shell's final radiation energy. Group 2
(0.7551–11.2 eV) leads at every peak. For fixed matter, atomic sources
and transport, the slope of group power with respect to its new energy
density is V/Δt + θ Δm c κ. Dividing by the storage slope V/Δt gives
the stiffness column in response.csv. At the peaks this factor ranges
from 4.22 × 10¹⁵ to 1.48 × 10¹⁶. Even an order-one ratio can arise
from a shift of only 1.4 × 10⁻¹⁶ of the group energy density. The
frozen estimate cannot bound the true coupled state error.

## What changes on the next update?

Re-evaluate each accepted stage on a copy using the diagonal proposal
with the unused Newton budget. In the full step at shell 18 the
intermediate group 2 residual flips sign. The independent material
replay repeats the original field, perturbs each band separately and
then updates all bands together, holding the H₂ transfer fixed. Band 7
in material.csv denotes that joint intervention. The reported g column
is the responding group. Only the shells with combined energy equations
are included. The two probes agree exactly on both stages and the
checkpoint. Powers below are in erg s⁻¹.

| Group 2, shell 18 | Intermediate | Endpoint |
|---|---:|---:|
| Original residual | +8.15227 × 10³² | +2.18138 × 10³³ |
| Explicit absorption change | −8.15227 × 10³² | −2.18138 × 10³³ |
| Change from κ and emissivity | 0 | 0 |
| Change from atomic lines | −8.15227 × 10³² | −2.33260 × 10³² |
| Resulting residual | −8.15227 × 10³² | −2.33260 × 10³² |

Perturbing group 2 alone gives the same results here. Its rounded stage
mean drops by one spacing each time. The exact arithmetic check treats
each stored binary64 input as a rational number, including both words of
the current and prior energy. Split the absorption change into the old
opacity times the energy change and the new energy times the opacity
change. The change in continuum arithmetic error is under 2 × 10²³
erg s⁻¹ here. The remainder after subtracting storage and all measured
source changes includes transport and rounding of the assembled rows.

The line term in this band is the sum of atomic bound–bound and
two-photon exchange in `src/hydro/ZoneResponse.jl`. H₂ escape has a
separate gas ledger. The experiment locates the discrete change in
atomic exchange. It does not establish which transition dominates or
whether the underlying susceptibility is correct. The full intermediate
stage gas check went from 0.981 to 1.228 times its limit on the copy.
Blindly applying that extra update would invalidate an accepted stage.

## Can the residual fall without changing the atomic input?

The remainders experiment varies only the low words of the group
energies in combined shells, skipping masked rows. For each positive
slope project the frozen-coefficient root onto the range of remainders
that still round to the same high word. The boundaries are the exact
midpoints to the adjacent floating values, moved one remainder spacing
inward if a tie would select the neighbour. This interval comes from
the checkpoint representation. It introduces no physical energy floor.
The high words keep the material input fixed. Only explicit absorption
and storage see the remainders.

The trial is inside the stage solve, before the angular history and
stage rows are finalized. Recalculate the full residual, verify exact
equality of all H₂ transfer inputs, and require unchanged combined
shells, remaining Newton budget, the original gas check, reduced gross
radiation power, merit and convection admissibility. The analytic
slope is local. The actual residual determines acceptance. Any failed
trial leaves the original solution intact.

[Updated work](remainder/work.csv) · [Timing](remainder/timing.csv) ·
[Trials](remainder/trials.csv) · [Same schedule](remainder/paired.csv) ·
[Refinement](remainder/profiles.csv) · [Fluxes](remainder/flux.csv) ·
[Peak changes](remainder/peak.csv)

All 14 trials passed, and the largest relative energy update was
2.17 × 10⁻¹⁶ or less. The additional tests of endpoint representation
exercise even and odd significands and asymmetric spacing at powers
of two. The split restart again reproduces the full endpoint. In this
table the signed and gross columns sum **radiation** residuals across
the interval in units of 10³⁶ erg. Each pair lists the second correction
alone, then the same solver with remainder adjustment.

| Parts | Signed | Gross | Largest local ratio | GMRES |
|---|---:|---:|---:|---:|
| 1 | +3.21 → +5.96 | 34.62 → 9.32 | 0.831 → 0.297 | 108 → 102 |
| 2 | −13.77 → +0.28 | 42.91 → 21.13 | 0.460 → 0.417 | 110 → 110 |
| 4 | −1.82 → −8.77 | 160.49 → 52.82 | 1.200 → 0.799 | 203 → 207 |

The separate signed **total** energy imbalances after adjustment were
3.29, 8.75 and 1.57 × 10³⁴ erg. A combined gas equation can close
despite opposite defects in the gas and radiation. A smaller gross
residual alone does not imply more accurate net energy exchange.
The first solve includes compilation and both series include observation
overhead. The step counts do not establish a runtime gain.

## What still needs work?

Between variants at the same resolution the largest change in
temperature is 1.22 × 10⁻¹⁰ K or less and in H₂ fraction at most
4.09 × 10⁻¹⁴. Across timestep refinements in the original experiment,
the peak temperature difference drops from 0.01455 K to 0.00342 K.
The largest absolute difference in H₂ fraction, at shell 21, drops
from 1.23 × 10⁻⁶ to 3.60 × 10⁻⁷.

The largest difference in time-averaged comoving IR flux is at face 33.
It grows from 1.60 × 10⁴ to 2.98 × 10⁴ erg cm⁻² s⁻¹ in both experiments.
A more accurate local absorption balance has little effect on this
[transport discrepancy](../../angular/README.md). Keep the correction
experimental. These diagnostics do not modify the continuous cloud.

The [restart interval](restart/README.md) tests both corrections on
a subsequent pair of retries with adaptive timesteps.

## Reproduction

Run in the verification checkout with Bash, HDF5 command line tools,
Python 3.12 and assertions enabled. The [parent archive](../replay.tar.xz)
provides the original managed inputs and the first two reference replays.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/retry/exchange
w=$(mktemp -d)
for src in "$d/.." "$d";do
  (cd "$src" && shasum -a 256 -c inputs.sha256)
  tar -xJf "$src/replay.tar.xz" -C "$w"
done
python3 -B test/check_accepted_exchange.py "$w/span" "$w/probe" "$w/results" 1 2 4
for p in 1 2; do
  for name in sequence radiation stage; do
    cmp "$w/probe/$p/$name.csv" "$w/candidate/$p/$name.csv"
  done
  for f in "$w/candidate/$p/"*.h5; do
    h5diff -q "$f" "$w/probe/$p/${f##*/}"
  done
done
for name in sequence radiation stage exchange; do
  cmp "$w/detail/1/$name.csv" "$w/probe/1/$name.csv"
done
h5diff -q "$w/detail/1/trial-1144.h5" "$w/probe/1/trial-1144.h5"
python3 -B test/check_material_response.py "$w/detail/1" "$w/results/material.csv"
python3 -B test/check_remainder_solve.py "$w/span" "$w" "$w/results/remainder" 1 2 4
for x in "$w/results/"*.csv "$w/results/remainder/"*.csv; do
    cmp "$x" "$d/${x#"$w/results/"}"
done
```

To repeat the integrations use the [same solver H and tables LIT](../README.md#reproduction)
as the parent study, with Julia 1.12.6. The probes run in separate
processes using one CPU thread each. Timings and memory use vary.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1
git show 1be8caa9a34a11dd44d23fdb15086545999ac99d:src/solver/ThermalClosure.jl >"$w/ThermalClosure.jl"
repeat_probe() {
    name=$1
    mode=$2
    shift 2
    julia --project="$H" --startup-file=no --compiled-modules=existing -t1 \
        test/precision_defect.jl "$mode" --closure "$w/ThermalClosure.jl" \
        --partition "$LIT" "$w/span" "$w/new-$name" 1143 1146 "$@"
    for f in "$w/$name/"*/*; do
        new="$w/new-$name/${f#"$w/$name/"}"
        case "$f" in
            *.h5) h5diff -q "$f" "$new" ;;
            */cost.csv) ;;
            *) cmp "$f" "$new" ;;
        esac
    done
}
repeat_probe probe --exchange 1 2 4
repeat_probe detail --components 1
julia --project="$H" --startup-file=no --compiled-modules=existing -t1 test/test_remainder_solve.jl
repeat_probe low --remainders 1 2 4
```
