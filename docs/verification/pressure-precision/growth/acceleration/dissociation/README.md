# Run 93 through central H₂ dissociation and a candidate accretion surface

Steps 147–186 of the [continuous 101-shell calculation](../../../exchange/surface/heat/closure/integrated/README.md)
use the thermal correction solver at 5cca66b4375fc5eb9ce5d0da346754240602c9fc.
All clock differences include both floating point words. These slices
come from one evolving state. The controller experiments use separate
outputs. The candidate surface is a diagnostic, with unresolved temporal
and spatial errors.

## When does the LW field matter?

The [step 155–160 replay](retries/README.md) separates the cost of
density-driven retries from the LW contribution to the time error.

[Direct exposure](screen.csv) · [Numerical heating experiment](birth93/thermal.csv) · [Checkpoint chemistry](history.csv)

The [earlier sample](../stages/history/window/exposure/README.md) ends
at 147. The maximum unshielded forward dissociation rate per molecule
times Δt first exceeds the proposed screening scale of 10⁻⁶ at step 169
in the new interval. It exceeds one at 178. At 179 the central column
including the current shell is 1.618 × 10³⁰ cm⁻². The maximum unshielded
exposure is 4.57 in shell 1. With Titan's outward molecular column the
maximum forward exposure is only 2.95 × 10⁻¹⁶ in shell 11. The peak
absolute *net* chemical effect of LW is 8.37 × 10⁻¹⁸ in shell 98. An
exposure uses a frozen endpoint rate. Values above one signal a short
timescale and cannot be read as fractions destroyed.

The outward column prescription needs independent validation for
internally generated light. The small shielded rates alone give
insufficient grounds to loosen the solve. On copies of each state
change group 3 energy and flux together, preserving reduced flux.
Re-evaluate the specific heating with all gas fields fixed. Sum absolute
changes across groups and multiply by Δt/cₛ² with cₛ² = (5/3) P/ρ.
The maximum response to a relative perturbation of 10⁻⁶ rises from
1.65 × 10⁻⁹ at 184 to 1.02 × 10⁻⁷ at 185 and **2.63 × 10⁻⁶ at 186**.
The last exceeds the Newton and line tolerances. The largest shielded
forward exposure there is 3.25 × 10⁻¹¹. The experiment measures
sensitivity at fixed gas state. It cannot infer the actual radiation
error. The [Run 92 test](../../../exchange/surface/README.md) found
the same constraint at a different step number. All 101 temperatures
remained inside the documented shielding temperature range through 186.
The [next eight steps](hot93/README.md) cross that limit and test the
sensitivity of the central chemical rate to one floating point spacing.

## Reaction precision and central inventory

[Rates, intervals and H₂ changes](rates.csv) · [Energy and work](energy.csv) · [Raw archive](dissociation.tar.xz)

The central fraction of H nuclei in H₂ drops from 0.515274 to 0.480095
between steps 178 and 179. At 178 the contiguous central region above
half contains 2.00617 M☉. At 179 even the centre is below half. The
reported zero for this diagnostic says nothing about the surviving
molecules farther out.

At 179 the separately saved central chemical rate is −7.057 × 10¹²
molecules cm⁻³ s⁻¹. The six channel values sum to **+9.994 × 10¹³**
at export precision. Three-body formation and HD exchange contribute
about ±1.624 × 10²¹ each. The solver evaluates the net before converting
individual channels to binary profiles. Holding that net and the
transport terms fixed at the endpoint gives Δx = −0.03785. The actual
change was −0.03518. This checks direction only. Exact step budgets
require the two transport and reaction quadratures.

The encoder stores a signed Float32 fraction m and binary exponent e.
For each nonzero exported channel intersect the half-spacing interval
|m| ± 2⁻²⁵ with [0.5, 1], then restore its sign and exponent. The
diagnostic adds these intervals with exact rational arithmetic. Zero
has its own encoding. This conservative enclosure covers storage
rounding only. Of 3,232 shell endpoints, 90 have a nontrivial interval
containing zero and 31 have a rounded sum opposite to the stored net.
The latter include the centre at 178 and 179. All intervals overlap
the corresponding stored net interval. This cannot validate internal
floating point arithmetic or resolve the [HD cycle inconsistency](../../../exchange/README.md).
Use the independent net field in the explorer and inspect
`centre_h2_sum_ratio` to check the central discrepancy.

## A moving surface can give an apparent mass loss

[Surface selection](birth93/selected.csv) · [Forces](birth93/forces.csv) · [Mass history](birth93/inflow.csv) · [Resolution](birth93/resolution.csv) · [Energy](birth93/energy.csv) · [Chemistry](birth93/history.csv)

The first protostar and 0.001 M☉ milestone files agree with step 184
under h5diff. The central temperature is 6,795 K, density 3.834 × 10⁻⁴
g cm⁻³ and molecular fraction 0.2440. The atomic criterion passes by
composition at this density and an inward velocity jump accompanies
the selected sonic transition. Faces count from the outer edge of
shell 1. The selected surface is face 19 at 2.425 R☉ with 0.001154 M☉
inside. The shock estimate is one face out. The slower Mach 0.1 region
extends only to face 11 at 0.307 R☉. Its largest static force imbalance
is 3.09% of gravity at the first face. This comparison excludes
advection and inertia. It does not establish hydrostatic equilibrium.

At 185 the surface retreats one face. The old radius gained 0.00019181
M☉ and the excluded shell accounts for −0.00040908 M☉. The flux
at face 21 at 184 is 0.1779 M☉ yr⁻¹ inward. The surface diagnostic's
arithmetic density average gives 0.2002 M☉ yr⁻¹. The local uniform-gas
Jeans length spans 14.2 and 13.9 shell widths in shells 19 and 20.
This does not measure shock resolution. The step lasting 26,220 s is
comparable to the core sound crossing time of 26,057 s. A refined
trajectory is needed before treating the inferred mass or timing as
converged.

## Reproduce from archives

Use Python 3.11+, HDF5 utilities and the verification checkout. Set
work to a fresh empty directory. The checks also use the archived
Run 93 step-zero state for the mesh comparison.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/pressure-precision/growth/acceleration/dissociation
for name in dissociation birth93 probe93 faces93 brackets; do
    folder="$d/$name"
    if [[ "$name" == dissociation ]]; then folder="$d"; fi
    if [[ "$name" == brackets ]]; then folder="$d/../stages/brackets"; fi
    (cd "$folder" && shasum -a 256 -c archive.sha256)
    tar -xkf "$folder/$name.tar.xz" -C "$work"
done
a="$work/dissociation"
s="$work/birth93"
o="$work/faces93"
cmp "$a/ck/ck_000000179.h5" "$s/ck/ck_000000179.h5"
for mark in protostar_criterion surface_mass_0.001; do
    h5diff -q "$s/ck/ck_000000184.h5" "$s/milestones/$mark.h5"
done
python3 -B -m unittest test_cloud_rate_precision
for root in "$a" "$s"; do
    dest="$d"
    if [[ "$root" == "$s" ]]; then dest="$d/birth93"; fi
    python3 -B scripts/cloud_molecular_history.py "$root" "$root/pin" | cmp - "$dest/history.csv"
    python3 -B scripts/cloud_hot_core.py "$root" --work | cmp - "$dest/energy.csv"
done
python3 -B scripts/cloud_rate_precision.py "$a" | cmp - "$d/rates.csv"
python3 -B test/check_collapse_lw.py "$a" | cmp - "$d/screen.csv"
python3 -B test/check_native_lw_competition.py "$s" "$work/probe93" | cmp - "$dest/thermal.csv"
python3 -B test/check_cloud_surface.py "$o" "$s/pin/diagnostics.csv" | cmp - "$dest/selected.csv"
python3 -B test/check_cloud_surface.py "$o" "$s/pin/diagnostics.csv" --balance | cmp - "$dest/forces.csv"
python3 -B scripts/cloud_accretion_window.py "$o" 184 185 186 | cmp - "$dest/inflow.csv"
python3 -B scripts/cloud_resolution.py --initial-root "$work/brackets/control" "$s" {180..186} | cmp - "$dest/resolution.csv"
```

For a fresh measurement set J to the solver checkout above and LIT
to the table root used for the original run. Work on copies only.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
jl=(julia --startup-file=no -t1 --compiled-modules=existing --project="$J" -O1)
"${jl[@]}" test/native_lw_competition.jl "$LIT" "$s" "$s/pin/prefix.sha256" "$work/probe" 180 186
"${jl[@]}" scripts/cloud_surface.jl "$LIT" "$s" "$s/pin/prefix.sha256" "$work/faces" 180 186 35
diff -qr "$work/probe93" "$work/probe"
diff -qr "$o" "$work/faces"
```
