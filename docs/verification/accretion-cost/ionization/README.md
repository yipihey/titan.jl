# Escaping light, internal transport and ionization in Run 100

**Keep the incoming CMB and allow signed deviations inside the cloud.**
Net radiation flows out in all six bands in this interval. The edge
has a large isotropic background and a small outward excess. That
excess is easily confused with the much larger outward flux measured
by inward-moving gas. The time error in the original calculation peaks
in ionizing gas near the protostar.

[Surface](surface.csv) · [All bands](bands.csv) · [CMB contrasts](background.csv) ·
[Interior fluxes](faces.csv) · [Time error](controller.csv) ·
[Refinement](agreement.csv) · [Energy](energy.csv) · [Totals](totals.csv) ·
[Archive](refinement.tar.xz) · [SHA-256](inputs.sha256)

## How much escapes?

Repeat steps 1022–1024 from the [independent z = 19 collapse](../README.md)
on the original schedule and with two and four subdivisions of each
interval. The three paths start at the same step 1021. Each then
evolves independently through 13,523.56 s without resetting its state
at the comparison times. All three match both clock words at every
original endpoint. The unmodified schedule reproduces the three full
checkpoint states. No retries occurred. These are diagnostic replays.

The surface is a fixed sphere of radius 2.682 × 10²⁰ cm. At the final
clock the first protostellar surface flag was only 11.26 days ago.
The light crossing time from the center is 283.46 years. Radiation
emitted there since the flag cannot physically explain this boundary
signal. This timing argument does not establish numerical causality or
identify the earlier sources. The separate steady H₂ line calculation
does not resolve light travel times.

At 54.5 K the incident IR intensity integrated over the incoming
hemisphere has flux magnitude 500.2623 erg cm⁻² s⁻¹. An isotropic
field has the same contribution in the other direction and zero net
flux. For example, in the first TR stage the gas moves inward at
2.94748 km s⁻¹. The correction to the gas-frame flux of +0.026231727
includes −0.019673784 in advection and −0.006557928 in pressure work.
The table uses the full precision values. All fluxes are positive
outward in erg cm⁻² s⁻¹. Both stages contribute with TR-BDF2 weights.

| Subdivisions | Mean net IR | Mean angular IR | Mean net LW | Outward band samples |
|---:|---:|---:|---:|---:|
| 1 | 1.4601947005 × 10⁻⁸ | 1.4601947007 × 10⁻⁸ | 5.435581 × 10⁻¹⁶ | 36/36 |
| 2 | 1.4601948328 × 10⁻⁸ | 1.4601948329 × 10⁻⁸ | 5.435581 × 10⁻¹⁶ | 72/72 |
| 4 | 1.4601948990 × 10⁻⁸ | 1.4601948989 × 10⁻⁸ | 5.435581 × 10⁻¹⁶ | 144/144 |

The moment and angular calculations share a solver constraint. Their
largest discrepancy of 6.61 × 10⁻¹⁸ tests internal consistency.
The outer IR energy density exceeds the CMB by about 9.24 × 10⁻¹²
fractionally. Its net flux is only 2.92 × 10⁻¹¹ of the incoming
magnitude. The direct CMB input at and above the LW edge of 11.2 eV
rounds to zero.

The angular sweep evolves the signed departure D from an isotropic
reference B. With constant B and intensity I = B + D the transfer
source j − χI becomes (j − χB) − χD. Incoming D is zero. The closure
and material interactions still use the total field. Zero-clipping D
would add energy where absorption reduces I below B, as in the
[cool sphere test](../../infrared-recovery/cloud/transfer/precision/ledger/README.md#can-a-uniform-floor-replace-the-incident-field).
Across 42 saved stage and endpoint states the minimum gas temperature
is 262.84 K and every shell has positive IR contrast. Neither a 54.5 K
gas floor nor a lower bound at the CMB energy density would engage.
All schedules use the same fixed background. This test does not cover
a cosmologically evolving radiation field.

## What controls the timestep?

At a later clock [the retry at step 1144](retry/README.md) came
from the independent gas balance after inner Newton convergence.
That replay separates coupling work from the time error below.
The [adaptive comparison after step 1250](correction/README.md)
tests the atomic correction on a second interval, including both
discarded attempts and the final gas and radiation balances.

The largest normalized error in 20 of 21 accepted steps comes from
H⁺ or T in shell 19. Its H⁺ fraction grows from 0.007224 to 0.011949
and T from 10,699 to 11,411 K. At the initial full step the signed
contribution of the log transform on a linear H⁺ history is −0.120.
The stage displacement adds +0.720. The observed curvature would
remain large without the coordinate contribution. The largest LW
term is 1.74 × 10⁻⁶ or less. On the first quarter step the IR term
in shell 32 reaches 0.04567, ahead of 0.03994 in H⁺, both well
below the acceptance limit of 1.2.

| Final difference, coarser minus finer | Original to half | Half to quarter |
|---|---:|---:|
| Temperature in shell 19 (K) | −0.04333 | −0.01105 |
| H⁺ in shell 19 | −3.4555 × 10⁻⁷ | −8.8182 × 10⁻⁸ |
| Rate through 3.140 R☉ (M☉ yr⁻¹) | +4.481 × 10⁻⁷ | +1.179 × 10⁻⁷ |
| Mean net IR flux at face 33 (erg cm⁻² s⁻¹) | −40,551 | −67,308 |

Each comparison uses identical physical endpoints. Only the first
interval has an identical starting state across all schedules.
In the refinement table, scaled differences are signed differences
of log values divided by 0.0003125, with the existing offset of
0.05 for H⁺ and H₂. The table gives the shell with largest absolute
scaled difference, or largest absolute physical difference for fields
without a scale. The u and F entries use the shell's outer face.
These comparisons omit solver weights. They measure solution
sensitivity separately from the controller's stage curvature.

## What remains uncertain?

The [two-sided transport comparison](interface/README.md) follows
the same initial state across the three intervals and checks whether
the interior flux difference survives a change of angular matching.
The [angular and radial tests](angular/README.md) isolate the incoming
illumination, compare the stationary flux with an independent integral
and repeat the first coupled step with finer angular sampling.

The largest change in mean net IR flux occurs at the outer face of
shell 32, face 33 counting the origin as face 1. At this location
the inner shell has over 1.29 million times the background energy
density. The discrepancy between half and quarter steps is 0.0107%
of the quarter-step flux. The largest absolute change in transported
energy occurs at face 34 because the area increases. The differences
grow from 2.40 × 10³⁵ to 3.60 × 10³⁵ erg. The interior table includes
the comoving flux, net transported flux including advection and work,
and angular flux before history projection. The solver blends the
angular constraint with the first moment equation using the tabulated
weight. [Earlier Run 99 trials](../../infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/step1397/transport/projection/tracked/README.md)
also found sensitivity in this region. Do not infer converged interior
radiation from agreement at the edge.

The mean mass gain inside 3.140 R☉ corresponds to 0.156988 M☉ yr⁻¹.
The whole cloud gains 2.1564 × 10⁻⁷ M☉, within 3.1 × 10⁻¹⁴ relative
to the imposed inflow. Escaped H₂ energy changes by less than
5 × 10⁻¹² fractionally between original and quarter schedules.

The accumulated signed energy imbalance grows from 1.16 × 10³⁵ to
4.55 × 10³⁵ erg. Recomputing gas storage with higher precision
gives 1.30 × 10³⁵ and 4.77 × 10³⁵ erg. The 128 and 192 bit probes
agree on those corrections at stored precision, retaining the
original atomic population solve. Holding isotope abundances fixed
only in this offline thermodynamic evaluation gives a sensitivity
of 9.19 × 10³⁴ and 4.93 × 10³⁵ erg. Most of that sensitivity comes
from the last ten shells. It cannot be subtracted as a known error.
The energy discrepancy and the internal IR flux both warrant further
investigation before loosening time tolerances.

The three schedules require 16, 31 and 61 H₂ transfers and 198,
250 and 422 GMRES iterations. Subtracting the recorded compilation
time from timed advances gives about 108, 165 and 300 seconds on a
shared machine. Process peak memory is at most 3.28 GB. These
figures include time-error instrumentation. They exclude postprocessing
and checkpoint writes. The replays leave the production runs unchanged.

## Reproducing the comparison

Use Python 3.12, the HDF5 command line tools and Bash from the
verification checkout. The parent archive supplies the original cloud
inputs, managed histories and selected checkpoints. The new archive
contains all intermediate stages and endpoints, the time error terms,
boundary samples, work counts and the independent storage evaluations.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c inputs.sha256)
(cd "$d/.." && shasum -a 256 -c inputs.sha256)
tar -xJf "$d/../inputs.tar.xz" -C "$w" data/start
tar -xJf "$d/refinement.tar.xz" -C "$w"
r="$w/data/start"
python3 -B test/check_accretion_refinement.py "$r" "$w" "$w/check"
for x in "$w/check/"*.csv; do cmp "$x" "$d/${x##*/}"; done
```

For fresh simulations in the same shell, set H to the clean production
checkout `d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb` and LIT to
the v1 molecular tables. Use Julia 1.12.6 and the [same package image
environment](../README.md#reproduction). Timing, allocations and
process memory are machine dependent.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
j=(julia --project="$H" --startup-file=no --compiled-modules=existing -t1)
trial=$(mktemp -d)
"${j[@]}" test/refine_accretion.jl "$LIT" "$r" "$trial" 1021 1024 1 2
"${j[@]}" test/refine_accretion.jl "$LIT" "$r" "$trial" 1021 1024 4
"${j[@]}" -O1 test/hot_background.jl --window "$LIT" "$r" "$trial" "$trial/surface.csv" 1021 1024
"${j[@]}" -O1 test/precision_storage.jl --partitions "$LIT" "$r" "$trial" "$trial/wide" 1021
python3 -B test/check_accretion_refinement.py "$r" "$trial" "$trial/check"
for p in 1 2 4; do
    for file in "$w/$p/"*.h5; do
        h5diff -q "$file" "$trial/$p/${file##*/}"
    done
done
```
