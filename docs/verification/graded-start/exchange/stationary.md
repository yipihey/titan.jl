# Does the H₂ recovery require a circulating chemical current?

No, given the archived temperatures and densities. The temporary rise
in the fraction of hydrogen nuclei in H₂ persists after enforcing
individual balance in the neutral reactions. It also occurs in the
hydrogen-only equilibrium calculation on the same thermal trajectory.
These are offline comparisons. They cannot determine how the thermal
trajectory itself would respond to a different network.

## What sets the direction?

For atomic and molecular hydrogen alone, write x = 2 n(H₂)/N with N
the number of neutral hydrogen nuclei per cm³. Then 2(1−x)²/x = K₂/N.
A fall in this ratio favors molecule formation. Between steps 448
and 466 compression more than offsets the increase in the dissociation
constant as the gas heats up. By step 493 the trend reverses again.

| Run 106 central step | K₂/N | Archived rates, stationary x | Balanced rates, stationary x |
|---:|---:|---:|---:|
| 437 | 0.013054 | 0.922384 | 0.922386 |
| 448 | 0.015325 | 0.916188 | 0.916190 |
| 466 | 0.010611 | 0.929741 | 0.929743 |
| 493 | 0.041103 | 0.866526 | 0.866530 |

In all [21 samples](stationary.csv) the hydrogen-only result differs
from the balanced x by less than 2.28e−5. The change between stationary
solutions is at most 3.57e−6 in x, while the HD fraction of neutral
deuterium falls by 0.030–0.063. Binding energy changes by −6.54e5
to −3.71e5 erg/g, below 4.07e−6 in magnitude per neutral nucleus in
units of kT. This is a difference in chemical energy at fixed T.
It excludes excitation, translational energy, radiation and all effects
of a changing temperature. Do not add the circulating power to the gas
energy equation. The [cycle](../cycle.md) returns the same species.

## Controlled subsystem

Freeze temperature, volume, the neutral collider coefficient C and
the dissociation constants at each sampled checkpoint. Verify that
both molecular density guards are inactive there. Set H = n(H),
D = n(D), y = n(H₂), z = n(HD). Eliminate the two atoms by conserving
N = H + 2y + z and M = D + z. Charged species, radiative reactions,
transport and other reactions are outside this subsystem.

```text
j = a D y − b H z
dy/dt = C (H² − K₂ y) − j
dz/dt = C (H D − K_HD z) + j
```

The archived coefficients are a = k54 and b = k55. The comparison
keeps a and K₂ fixed and sets b = a/Q and K_HD = K₂/Q using the
[bound-level quotient](spectrum.md). This enforces a common neutral
equilibrium without prescribing an abundance. It makes no change to
the charged sector or the production code. At fixed H the steady
equations give a quadratic in y with one positive root. Bisection
on H between zero and N closes the hydrogen inventory. Julia uses
192-bit arithmetic for the roots and the linearized relaxation times.
The input coefficients and saved results have Float64 precision.

The archived stationary state has nonzero j, reported as cycle in
cm⁻³ s⁻¹. In the comparison all three pairs balance separately.
The fast and slow times in seconds are the negative reciprocals
of the two Jacobian eigenvalues at each stationary point. The
archived slow time spans 0.0356–913 s. Even the shortest ratio of
accepted duration to slow time exceeds 2,360. The change in the slow
time is below 1.51e−5 relative. This local calculation gives no bound
on transport error or on the cost of an abrupt rate change during
an implicit step.

In the CSV, Htot and Dtot are N and M. H2 and HD are the checkpoint
densities. The old and ref prefixes denote stationary states. Number
densities and K values are in cm⁻³, C, a and b in cm³/s, T in K,
rho in g/cm³ and v in cm³. The sampled central sphere comprises one
shell on Run 106 and two on Run 107. Each fine shell is solved
separately. The samples span the [chemical and line reversals](../turnover/README.md).

## Reproduction

Use the archived solver projects, data and run directories from the
[turnover study](../turnover/README.md) and HD from the [spectrum check](spectrum.md).
The Python test checks atom inventories, all three reaction currents,
binding energy and eigenvalue invariants using centered differences of
the two quadratic source functions.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --project="$SRCF" --startup-file=no --compiled-modules=existing scripts/hd_stationary.jl "$TABLES" "$HD" "$F" "$OUT/base.csv" 437 447 448 456 457 466 493
julia --project="$SRCJ" --startup-file=no --compiled-modules=existing scripts/hd_stationary.jl "$TABLES" "$HD" "$J" "$OUT/fine.csv" 439 449 450 458 459 468 494
{ cat "$OUT/base.csv"; tail -n +2 "$OUT/fine.csv"; } > "$OUT/stationary.csv"
cmp "$OUT/stationary.csv" docs/verification/graded-start/exchange/stationary.csv
python3 -B test/test_hd_stationary.py
```
