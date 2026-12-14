# Central H₂ destruction in Run 57

The [net central rate](centre.csv) changes from +7.53 to −138.7
molecules cm⁻³ s⁻¹ between steps 185 and 186 as the temperature
increases from 1511 to 1533 K. The [molecular fraction](core.csv)
peaks locally at 99.09% of central H nuclei in H₂ at step 185.
The [independent source calculation](sources.csv) separates advection,
mixing and chemistry. All three affect abundances. Only chemistry
determines the destruction region shown in the explorer.

At step 192 the [contiguous destruction region](integrated.csv)
contains 44 shells inside 1.3951e14 cm. The central H₂ fraction is
97.42% at 1698 K. Its chemical rate is −1.6505e−10 s⁻¹ while the
magnitudes of advection and mixing are below 2.2e−19 s⁻¹. The entire
cloud still gains 1.837e47 molecules per second from chemistry. The
[edge data](edges.csv) include the centre and shells 40–45.

At step 190 the magnitude of the central neutral three-body
[binding term](binding.csv) first exceeds the line loss during this
reversal. At 192 dissociation absorbs 265.0 erg g⁻¹ s⁻¹ and lines
remove 142.1 erg g⁻¹ s⁻¹. The [central diameter](check.csv) has
101 lines with optical depth at least unity at systemic velocity.
The largest depth is 759.5. The [energy ledger](conservation.csv)
and [integrated line energies](lines.csv) cover steps 182–192.
The [HD cycle discrepancy](../../z19-wide/three-body/hd-cycle/README.md)
limits physical interpretation of chemistry near equilibrium.

## Comparing clocks

The [Run 56](z19-time-wide.csv) and [Run 57](z19-density-update.csv)
files bracket the first crossing of each indicated peak gas density.
Use saved states on either side without interpolation. The inputs and
initial state match. The solvers differ in several numerical choices,
including angular transport and precision of gas and radiation storage.
The comparison cannot attribute a time shift to a single change.

Subtract 4,354,500 yr from both ages for the table.

| Density (g cm⁻³) | Run 56 (yr) | Run 57 (yr) | Run 56 peak T (K) | Run 57 peak T (K) |
|---:|---:|---:|---:|---:|
| 1e−11 | 1.10–4.03 | 17.65–20.62 | 1389–1416 | 1399–1429 |
| 5e−11 | 15.64–16.62 | 30.65–31.90 | 1563–1582 | 1558–1581 |

At 5e−11 g cm⁻³ these brackets imply a delay of 14.03–16.27 yr.
The thermal tracks are much closer at similar densities than at a
common age. In the mobile explorer select Run 57 at 181 and overlay
Run 56. Matching central log density chooses step 169, 16.55 yr
earlier and 1389 K. Matching the nearest time chooses 179, 0.035 yr
earlier and 1605 K. The selected Run 57 temperature is 1399 K.
The displayed offsets use both clock words. Years are elapsed from
the simulation origin. The runs share the same origin here.

## Convection during reversal

Two separate replays agree on 792 interior faces over steps 185–192.
The production [response](parcel-summary.csv) uses the actual turnover
frequency in each shell. The [first positive radius](first-face.csv)
is the only face with positive superadiabatic drive in production,
and only at 190 and 191. Its turbulent speed peaks at 1.93e−12 cm/s,
then remains nonzero at 192 when the drive is negative. The largest
absolute convective contribution over all these faces is 2.18e−20
erg g⁻¹ s⁻¹ or less. This is negligible for central H₂ destruction.

The two diagnostic limits change only parcel derivatives while
holding the ambient gradient fixed. Omitting explicit equilibrium
radiation terms at the saved frequency gives two nonpositive Γ₁
and 33 nonpositive heat capacities in 100 shells at each endpoint.
Seven of the resulting [positive drives](positive.csv) touch a
nonpositive heat capacity at each sample. Freezing composition gives
positive heat capacities and Γ₁ throughout, with no positive drives.
Applying the 54c5d2d map alone changes two drive signs per snapshot
in the gas-only response at the saved frequency and none with the
production response. This does not resolve the underlying heat
capacity issue. None of the alternate derivatives enter Run 57.

## Reproduce

Use the [Run 57 environment](../README.md), solver 900a318f,
Run 56 as OLD, the original tables, a fresh OUT and the viewer URL.
The separate [Run 56 record](../../z19-wide/three-body/hd-cycle/README.md)
provides OLD_PREFIX through step 210. The exact population check
failed at step 179 with -O0. All 14 endpoints passed with the
recorded -O2. Preserve this flag as well as the thread count.
The replay now warns when the selected optimization differs.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
mkdir "$OUT"
d=docs/verification/z19-density
f="$d/destruction"
p="$OUT/through192"
python3 -B scripts/cloud_prefix.py "$RUN" 192 "$p" --extend
cat "$d"/{startup,continuation,crossing,origin,fallback,thermo,molecular,iteration,opaque,sequence,destruction}/prefix.sha256 | cmp - "$p/prefix.sha256"
cmp "$OLD/config.toml" "$RUN/config.toml"
cmp "$OLD/boundary.toml" "$RUN/boundary.toml"
python3 -B scripts/compare_cloud_states.py "$OLD/ck/ck_000000000.h5" "$RUN/ck/ck_000000000.h5" | cmp - "$d/startup/start.csv"
for path in "$OLD" "$RUN"
do
  python3 -B scripts/cloud_density.py "$path" --shell 53 --density 1e-14 1e-13 1e-12 1e-11 2e-11 5e-11 | cmp - "$f/$(basename "$path").csv"
done
python3 -B scripts/cloud_line_budget.py "$p" > "$p/lines.csv"
for k in solver conservation diagnostics radiation_budget h2_stages lines
do
  awk -F, 'NR==1||$1+0>181' "$p/$k.csv" | cmp - "$f/$k.csv"
done
python3 -B scripts/cloud_chemistry.py "$RUN" 179 192 | cmp - "$f/centre.csv"
python3 -B scripts/cloud_molecular_core.py "$RUN" 179 192 | cmp - "$f/core.csv"
for k in integrated binding
do
  python3 -B scripts/cloud_chemistry.py "$RUN" 179 192 --zone "$k" | cmp - "$f/$k.csv"
done
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER")
"${j[@]}" scripts/line_depths.jl "$TABLES" "$OUT/depth" "$RUN" 0 192
python3 -B scripts/check_line_depths.py "$TABLES" "$RUN" "$p" "$OUT/depth" | awk -F, 'NR==1||$1>178' | cmp - "$f/check.csv"
"${j[@]}" scripts/cloud_convection.jl "$TABLES" "$OUT/chem" "$RUN" {179..192}
x="$OUT/chem/convection.csv"
awk -F, 'NR==1 || $2==1 || ($2>=40 && $2<=45)' "$x" | cmp - "$f/edges.csv"
python3 -B scripts/cloud_central_h2.py "$RUN" "$x" | cmp - "$f/sources.csv"
node test/explorer_destruction.cjs "${URL}?run=run57" "$x"
node test/explorer_elapsed_offset.cjs "${URL}?run=run57" "$OLD_PREFIX/diagnostics.csv" "$p/diagnostics.csv"
"${j[@]}" scripts/cloud_parcels.jl "$TABLES" "$OUT/parcel" "$RUN" {185..192}
"${j[@]}" scripts/cloud_eddy_balance.jl "$RUN" "$p/prefix.sha256" "$OUT/eddy" 185 192 99 "$TABLES"
"${j[@]}" scripts/cloud_parcel_limits.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$OUT/limits" 185 192 --evolved
python3 -B test/check_parcel_limits.py "$OUT/limits" "$OUT/parcel" "$OUT/eddy" --evolved 185 192 | cmp - "$f/positive.csv"
cmp "$OUT/limits/summary.csv" "$f/parcel-summary.csv"
awk -F, 'NR==1||$2==1' "$OUT/parcel/parcels.csv" | cmp - "$f/first-face.csv"
awk -F, 'NR==1||$1>=185' "$x" | cmp - "$OUT/parcel/convection.csv"
python3 -B scripts/cloud_prefix.py "$RUN" 192 "$p"
```
