# A coupled molecular source test on the red cloud

Run 53 is a fresh calculation **from the initial profile** of the
red dotted ABN02 experiment. Its clock starts at zero. It does not
continue Run 49 or the earlier z = 19 cloud. The mass of gas is
20,000 M☉. The first shell fills the sphere from r = 0 to
2.0871 × 10⁹ cm. Keep the same radial grid and velocity field,
static halo, gravity work, chemistry, convection, H₂ line transfer
and collision-induced absorption. No central adjustment or wave
damping is applied. The [initial comparison](coupled/initial.csv)
finds identical values throughout all 48 reported fields.

## Source accounting

For the analytic molecular rates in the group, write the net
gas energy loss per volume as

    q(E) = j (1 − E/Eeq),      Eeq = a T⁴ b_IR.

The emission j is the rate at zero incident energy. The associated
absorption per length is j/(c Eeq). The existing emission-only
convention applies if the group has no Planck weight. Compute both
quantities directly to avoid division by the net loss near LTE.
The solver adds j/ρ and the corresponding mass absorption to the
angular source and adds the absorption per length to the ray
extinction. Only the existing net rate enters each energy equation,
once with opposite signs. The continuum still has to pass its own
gain check. Continuum diffusion, radiation force and the background
opacity for the resolved H₂ lines retain their original coefficients.

In Run 53 the only analytic molecular term is HD. H₂ has an explicit
transfer solution and its escape channel is separate. A run with
analytic H₂ cooling instead uses that rate in the group too. The
signed atomic line exchanges remain in the energy rows. They contain
radiative pumping and two-photon terms, so using a net loss as a
positive spontaneous emission is not generally justified.

The [static comparison](README.md) shows that the revised source
improves flux at fixed gas state. This includes the angular integration
change in b5cfe150. Comparing Runs 49 and 53 tests their combined
effect. It does not isolate each change in a time-dependent cloud.

## The acoustic peak survives

All 28 checkpoint clocks match Run 49 in both parts. The final time
is 171343864040.43484 s with zero low component, or 5,429.56 years.
The [peak](coupled/speed.csv) first appears on face 123 at step 26
and moves inward to face 121 at step 27. It has two positive samples.
The [resolution study](../../red/density/space/wave/README.md)
provides a better speed estimate and shows sensitivity in amplitude.
An acoustic readjustment is consistent with the signal. No change
to the initial gas pressure is justified by its mere presence.

| Final measurement | Run 49 | Run 53 |
|---|---:|---:|
| Radius of peak outward speed (pc) | 0.00288549 | 0.00288549 |
| Peak outward face speed (m/s) | 11.94019736 | 11.94019767 |
| Maximum outward shell Mach number inside plateau | 0.00700558 | 0.00700558 |
| Central temperature (K) | 257.028381 | 257.028376 |
| Centre minus shell 2 temperature (K) | +1.04 × 10⁻⁹ | −9.78 × 10⁻¹² |
| Escaped H₂ line energy (erg) | 4.361339586 × 10⁴⁴ | 4.361339580 × 10⁴⁴ |
| Cumulative signed energy imbalance (erg) | −2.55 × 10³⁹ | −1.72 × 10³⁹ |

The [temperature contrast](coupled/settling.csv) is below 1.13 × 10⁻¹⁰ K
in magnitude throughout Run 53. No shell contributes more than 6.46%
of the instantaneous positive H₂ losses. The
[largest temperature difference anywhere between the two profiles](coupled/state-27.csv)
is 5.96 × 10⁻⁶ K rounded up. These measurements cover only this
interval. They do not exclude wall heating later.

## Flux improves but excess energy changes sign

Remove the known comoving dipole of the incident bath from the
first noncentral face flux. Divide its luminosity by the central
sphere volume. This gives 3 F_corrected/r. Compare with q, the
instantaneous net group emission per volume in the radiation energy
equation. See [baseline](coupled/baseline-balance.csv) and
[revised](coupled/balance.csv). The source and divergence are in
erg cm⁻³ s⁻¹, the flux in erg cm⁻² s⁻¹. The storage column is
(q − 3 F_corrected/r)/B in s⁻¹, where B is the incident group energy
density. It omits motion of the excess and pressure work. It is an
endpoint diagnostic, not the integrated step energy balance.

| Final diagnostic | Run 49 | Run 53 |
|---|---:|---:|
| Central divergence / q | 0.00076488 | 1.01951 |
| Shell 2 solver excess / B | +0.00380855 | −0.0000729290 |
| Shell 2 replay excess / B | +2.31459 × 10⁻⁷ | +2.31459 × 10⁻⁷ |

The [transient replay](coupled/ir.csv) uses the actual Run 53
medium. The [combined refinement](coupled/ir-audit.csv) changes
its final excess by 2.12 × 10⁻¹² B rounded up. The solver–replay
gap decreases in magnitude by a factor of 52.05. Its sign reverses.
The solver has a deficit at every accepted endpoint. Its total
energy density remains positive. A ratio of total solver to replay
energies of 0.99992684 masks a deficit 315 times the magnitude of
the predicted excess.

The replay omits velocity terms, holds the gas history fixed and
does not recompute atomic rates in the new field. Its refinement
test cannot bound those omissions. The stationary angular sweep
still uses different averages for the continuum optical path and
source, and omits the signed atomic lines. The isolated
[turn-on test](turnon.md) independently demonstrates the missing
transient storage. Neither a numerical energy floor nor smoothing
the central gas would remedy that problem.

## Cost and provenance

The [step history](coupled/solver.csv) records 27 accepted steps,
no retries, 218 Newton and 318 GMRES iterations and 81 H₂ transfers
after initialization. Recorded step times sum to 771 s, including
305 s in step one with compilation. The one-thread process took
about 908 s including initialization and output. Its
[peak RSS](coupled/status.toml) was 7.08 GB. The final step allocated
328 MB cumulatively. RSS includes Julia and compilation. These
figures are substantial for 200 cells. They do not establish a
scaling law or a speed improvement under controlled load.

The local [archive digest](coupled/archive.sha256) covers the complete
run directory with all 28 checkpoints, the captured solver sources,
inputs, exporter and ledgers. External table data remain a separate
dependency. The [input and checkpoint hashes](coupled/prefix.sha256)
bind the comparison to this archive. The explorer served the same
2,979,200 bytes of profiles as the original export. Its IR comparison
was checked at each step with the archived audit and two-part clock.

## Unresolved validation failures

An independent production suite on the quadrature-only revision
passed 397 checks and failed two. In the 100-zone analytic-H₂ ABN02
test after two steps the group 4 flux derivative mismatch was
1.19954 × 10⁻⁴ against a threshold of 10⁻⁴. For an ionization front
with convection off, the largest best temperature discrepancy was
6.29404 × 10⁻⁹ and the largest adjacent pair discrepancy was
1.41498 × 10⁻⁸ against limits of 2 × 10⁻⁹ and 10⁻⁸. The earlier
CIA checkout also produced those two temperature errors.

The [focused probe](coupled/derivatives.jl) on the coupled source
revision gives [these measurements](coupled/derivatives.txt).

* The original two-point check with the origin velocity held fixed
  gives 1.13719 × 10⁻⁴ in F₄. It also reports 1.58349 × 10⁻⁶ in
  E₁, above 10⁻⁶. Repeated automatic derivatives are bit identical.
* As a separate experiment the five-point helper uses all variables.
  On its six standard spacings the largest best F₄ error is
  1.12625 × 10⁻⁴. On the existing jittered fixture it falls to
  6.02 × 10⁻¹². The limiter is a candidate. The perturbation affects
  multiple variables and does not isolate the cause.
* For the temperature row at node 15 of the ionization front the
  five-point result reproduces the failure above. Adding intermediate
  spacings still leaves a best discrepancy of 5.64 × 10⁻⁹.
  The extended scan includes two machine representations near 0.01.
  It is diagnostic only. Do not treat them as a convergence plateau.

No acceptance criterion has changed. The five-point probe is
independent of the actual cloud run. Its production test fixture
is different from the red explicit-line calculation. To repeat it,
use the one-thread environment below and run from the analysis checkout.

```sh
TITAN_GATES_SCRATCH="$(mktemp -d)" julia --startup-file=no --compiled-modules=existing \
  -O0 -t1 --project=. docs/verification/continuum/angular/coupled/derivatives.jl
```

## Reproduction

Use the [Run 49 archive, TABLES, FIT and SOLVER](../../red/density/settling/rays/README.md#reproduction)
and the matching Julia 1.12.6 Manifest. Run from the analysis checkout.
Set SOURCE to a checkout of d344865d444269cc48b1edf5bdda1a0dd2303063.
Use the archived Run 53 directory as RUN for exact comparisons. For
a new experiment use a fresh path. The wall budget can stop a run at
an earlier step on a slower computer. The launcher records the actual
clocks, file digests and solver parameters. Recheck them before comparing.

```sh
set -eu
export JULIA_NUM_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1
out=$(mktemp -d)
RUN="$out/red-angular-hd"
mkdir "$out/bin"
printf '%s\n' '#!/bin/sh' "exec \"$(command -v julia)\" --compiled-modules=existing -O2 -t1 \"\$@\"" > "$out/bin/julia"
chmod +x "$out/bin/julia"
PATH="$out/bin:$PATH" "$SOURCE/bin/titan" run eulerian --red-density \
  --cloud-msun 20000 --nz 200 --rtol 0.005 --compatible-gravity-work \
  --h2-tables "$TABLES" --cia --every 1 --snap 1 --steps 128 --wall 2300 \
  --until 1.7134386404043484e11 --out "$RUN"
"$SOURCE/bin/titan" status "$RUN"
```

The following commands require the full 27-step interval. The baseline
medium is extracted with its original solver. The replay uses its own
angular history. It does not modify a checkpoint.

```sh
p=docs/verification/red/density/settling/rays
out=$(mktemp -d)
for file in Manifest.toml config.toml boundary.toml
do
  cmp "$FIT/$file" "$RUN/$file"
done
for step in 000000000 000000027
do
  python3 -B scripts/compare_cloud_states.py "$FIT/ck/ck_$step.h5" \
    "$RUN/ck/ck_$step.h5" > "$out/state-$step.csv"
done
python3 -B scripts/red_wave_speed.py "$RUN" 27 > "$out/speed.csv"
python3 -B scripts/red_reversal.py "$RUN" 27 --settling > "$out/settling.csv"
python3 -B scripts/cloud_prefix.py "$RUN" 27 "$out/data" --extend
medium() {
  julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$1" \
    scripts/cloud_ir_medium.jl "$TABLES" "$2" "$3" "$out/$4" 27
  python3 -B scripts/cloud_ir_balance.py "$2" "$3" "$out/$4/medium.csv" 27 > "$out/$4.csv"
}
medium "$SOLVER" "$FIT" "$p/fit/prefix.sha256" baseline
medium "$SOURCE" "$RUN" "$out/data/prefix.sha256" revised
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOURCE" \
  scripts/cloud_ir_history.jl "$out/revised/medium.csv" "$out/replay"
python3 -B scripts/cloud_ir_audit.py "$out/replay" "$out/data" > "$out/ir-audit.csv"
bin/titan explore "$RUN" --ir-replay "$RUN" "$out/data/prefix.sha256" "$out/ir-audit.csv"
```

See the [time-dependent IR experiment](transient.md) for the matching cloud, angular storage and boundary work tests.
