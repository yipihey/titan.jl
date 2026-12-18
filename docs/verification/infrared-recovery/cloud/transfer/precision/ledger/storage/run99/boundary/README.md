# Is the microwave background driving the retries?

The [later surface and core checks](../../../../../../../../late/deuterium/transport/solver/arithmetic/energy/README.md)
repeat the flux comparison through step 1502 and reconstruct the
energy transported between the central shells at step 1496.

The [later 34-iteration step](step1397/README.md) separates the H₂
timestep error from the repeated interior gas energy checks.
The [step 1495 retry and eight-step comparison](step1495/README.md)
measure the work and conservation tradeoff of a second correction.

The [full interval through step 1227](through1227/README.md) includes
the original states on both sides of the coupling rejection.
The [two replay tests](correction/README.md) recover the original
proposals at steps 1197 and 1241 with unchanged tolerances. Interior
IR flux differences persist under timestep refinement.
The [subsequent managed interval](through1308/README.md) retains the
original solver and includes the second retry.

Keep the incoming 54.5 K field and solve for the signed difference in
infrared intensity. The uniform part has zero flux in the fixed cloud
frame. Along a ray with extinction χ and emissivity j, writing
I = B + D changes the source to j − χB and the absorption to −χD
for constant B. Incoming D vanishes. Titan uses this split in the
time-dependent IR sweep, restores B in the angular pressure factor
and accounts for the motion of the gas at the boundary. It still
transports the spatially varying part and couples to the total field.

Clamping D to zero from below would inject energy wherever absorption
produces a deficit. The [signed sphere test](../../../README.md#can-a-uniform-floor-replace-the-incident-field)
measures the effect. A gas temperature floor would add heat without a
radiative exchange. Neither operation is justified by the following data.

## Background versus flux

[Cloud starts](startup.csv) · [Run 99 temperatures and contrasts](bath.csv)
· [Flux components](flux99.csv) · [Six bands](bands99.csv) · [Rays](annuli.csv)

The [two matched initializations](../../../../../../nested/README.md)
start with zero contrast. Through step 12 the gas is above 174 K and
the IR excess stays nonnegative on both grids. By step 12 the fractional
excess at the outer edge is 7.01 × 10⁻¹⁹ on 101 shells and 5.16 × 10⁻¹⁹
on 202. These differences require the stored low word. Their small
size makes a relative accuracy demand on the excess alone problematic.
The sampled states leave the gap between startup and early accretion untested.

At [Run 99 step 1185](../later/README.md), the gas at the boundary
flows inward at 2.94748 km s⁻¹. The net radiation flux points outward
in all six groups. The coolest gas in the 127 archived profiles
exceeds 262 K. The outer IR energy density is only 9.24 × 10⁻¹²
above the background in fractional terms.

| Endpoint flux | erg cm⁻² s⁻¹ |
|---|---:|
| Incoming IR magnitude | 500.2623 |
| Comoving IR | +0.026231727 |
| Advection | −0.019673784 |
| Pressure work | −0.006557928 |
| Net IR in the cloud frame | +1.4601452 × 10⁻⁸ |
| Net Lyman–Werner | +5.43558 × 10⁻¹⁶ |

The components in the table are rounded. The net IR flux calculated
at full precision agrees with the independent angular sum to within
2.3 × 10⁻¹⁸ erg cm⁻² s⁻¹ at both stages. At 54.5 K the 11.2 eV
lower edge of the LW band exceeds 2300 kT. The direct CMB intensity
there underflows to zero in Float64.

![IR intensity and cumulative net flux by projected radius](disk.svg)

The central ray has 65.5% excess intensity but a very small projected
area. The half-light radius measures projected light and does not locate the emitting gas.
The light crossing time is 283.46 years, while the first positive
surface flag was 8.31 days earlier. Radiation produced in the center
since then cannot physically account for the signal at the edge.
Neither this timing argument nor the angular sum establishes numerical
causality. The separate H₂ line calculation uses steady transfer.

## Why step 1197 cost 414 GMRES iterations

[Work by stage](breakdown.csv) · [Before each line search](residuals.csv) ·
[Newton exits](returns.csv) · [Gas energy checks](closures.csv) ·
[Replayed step](sequence.csv) · [Two original states](retry.tar.xz)

The controller reports one Newton retry. **All 59 individual Newton
solves converged.** The outer coupling loop exhausted its budget
while checking the gas energy left after subtracting the radiation
equations from the combined energy equation. The solver tried the
same endpoint again from the intermediate state with fresh transport
and no cross-stage reuse. It then halved the original 8275.91 s step.

| Attempt | Newton calls | Newton iterations | GMRES |
|---|---:|---:|---:|
| Full step, intermediate | 3 | 8 | 31 |
| Full step, endpoint | 25 | 29 | 165 |
| Full step, fresh endpoint | 25 | 29 | 158 |
| Half step, intermediate | 4 | 8 | 39 |
| Half step, endpoint | 2 | 5 | 21 |

The gas test requires |R_gas| Δt ≤ 10⁻⁶ m c_s² in each shell,
where Δt is the stage duration. The first local correction includes
IR. In each full endpoint attempt 24 of 25 first corrections failed
in shell 17 by factors of 1.157–1.794. The alternative correction
excluding IR also failed in all 24 cases. Both half-step endpoint
checks passed on their first correction, at 0.436 and 0.309 of the
limit. These ratios measure numerical error in the gas equation.

At the peak of each failing first correction in those full endpoints,
the magnitude of the group 2 energy residual (0.7551–11.2 eV) was
0.9996–1.0057 times the gas residual magnitude. The LW term was
less than 8.64 × 10⁻¹⁰ times that magnitude. Terms are signed and can
cancel. The maximum pre-search weighted residual on the outer IR rows
was 6.12 × 10⁻¹⁸ or less, and on outer LW rows below 1.95 × 10⁻²⁰.
Inner LW rows sometimes led the Newton residual. That does not imply
they caused this rejection.

The two full endpoint attempts returned identical Newton convergence
metrics. After the first call even their recorded pre-search diagnostics
agree apart from counters. This is evidence of repeated work, insufficient
to guarantee identical states on arbitrary retries. A useful next
experiment is to include the response of neighboring fluxes in the local
continuum correction around the shock. Compare the full gas, radiation,
line and conservation checks at unchanged tolerances before considering
a solver change. No physics or stopping rule changed here.

The replay reproduces the entire endpoint and all 414 linear iterations.
The managed process reused one H₂ field and evaluated 12 transfers.
The separate process evaluated 13 with a cold cache. The observer runs
only in the replay process and verifies source hashes. The raw thermal
table records the worst gas shell at each check. Its E columns are signed
energy residuals in erg s⁻¹. A successful thermal test alone does not
guarantee that every other trial acceptance condition passed.

## Reproduction

Use Bash from the verification checkout with Python 3.12 and HDF5 tools.
The [Run 99 experiment](../../../retry/span/branch/README.md#reproduce)
defines T (Julia 1.12.6 solver d8a19c71) and LIT (verified v1 tables).

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/transfer/precision/ledger
b="$d/retry/span"
a="$d/storage/run99"
r="$a/later"
w=$(mktemp -d)
for dir in "$b" "$b/branch" "$a" "$r"; do (cd "$dir" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$b/branch/branch.tar.xz" -C "$w" branch
mv "$w/branch" "$w/live"
tar -xJf "$a/extension.tar.xz" -C "$w"
tar -xJf "$r/through1185.tar.xz" -C "$w"
u="$a/boundary"
g=docs/verification/infrared-recovery/cloud/nested
for dir in "$u" "$g"; do (cd "$dir" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$g/start.tar.xz" -C "$w"
tar -xJf "$u/retry.tar.xz" -C "$w"
tar -xOf "$d/run98.tar.xz" sample/clocks.csv >"$w/flag.csv"
python3 -B test/check_precision_surface.py "$w/live" "$w/flag.csv" "$u" "$w/bath.csv"
python3 -B test/plot_precision_surface.py "$u/annuli.csv" >"$w/disk.svg"
python3 -B test/check_precision_newton.py "$w/start" "$w/cut" "$u" "$w/analysis"
for f in "$w/bath.csv" "$w/disk.svg" "$w/analysis/"*.csv; do cmp "$f" "$u/${f##*/}"; done
```

To repeat the solvers using those same inputs, run

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
jl=(julia --project="$T" --startup-file=no --compiled-modules=existing -t1)
"${jl[@]}" test/precision_annuli.jl "$LIT" "$w/live" "$w/edge" 1185
"${jl[@]}" test/precision_newton.jl "$LIT" "$w/cut" "$w/check" 1197
h5diff -q "$w/check/trial-1197.h5" "$w/cut/ck/ck_000001197.h5"
for f in "$w/edge/"*.csv "$w/check/"{residuals,returns,closures,sequence}.csv; do
    cmp "$f" "$u/${f##*/}"
done
```
