# Resolving travel time on a fixed cloud grid

**The two spatial moments improve smooth signals but fail a short
pulse.** Follow the radiation along characteristics for the next
coupled comparison. Keep the current solver for the ongoing calculation.
These tests use the [Run 100 history and geometry](../README.md).
Neither the radiation pressure nor the gas state is solved again.

The [restart experiment](window/README.md) keeps every strip that
can reach a face during the chosen time interval. It removes the
premature response seen below and measures the cost of rebuilding
the field from stored shell coefficients.

[Flux comparison](response.csv) · [Input sampling](slabs.csv) ·
[Compression](compression.csv) · [Characteristic runs](paths.csv) ·
[Pulse](pulse.csv) · [Moment runs](sweep.csv) ·
[Frequency response](errors.csv) · [Complex amplitudes](modes.csv) ·
[Checksums](inputs.sha256)

## Smooth signals

The independent surface integral at step 1021 gives
1.29625583 × 10⁻⁸ erg cm⁻² s⁻¹ for the linearly interpolated source.
Compare on the original 101 shells, with one annulus per shell and one
step per snapshot interval. The original formal sweep overshoots by
12.545%. Two spatial moments give 1.29529203 × 10⁻⁸, low by 0.0744%.
All 2,884,560 segment updates satisfy the necessary positivity tests
without projection. The largest local imbalance divided by the sum of
absolute row terms including one bath intensity is 3.06 × 10⁻¹⁶.

For a small periodic source in shell 30 the following are errors in
complex amplitude at face 33 relative to the continuous-angle reference.
R is the radius of that face. Each period has 2,048 timesteps.

| Period | Original | Two moments | Two moments, four annuli and four pieces |
|---|---:|---:|---:|
| R/c | 119.81% | 12.17% | 0.065% |
| 4R/c | 30.73% | 1.03% | 0.086% |
| 64R/c | 1.85% | 0.58% | 0.026% |

The first two columns of results use one path per annulus with no
subdivision. For R/c the phase lead falls from 98.5° to 6.39°.
The reference includes angular error. For example, at 16 annuli and
one piece the error at R/c is 15.18%. The coarser angular grid partly
cancels the spatial error. The frequency test diagonalizes the two
TR-BDF2 stage equations at each frequency and checks the result by
substitution into both original equations at every segment. Across
270 cases the largest discrepancy is 2.12 × 10⁻¹⁵ or less in units
of the imposed source function amplitude.

## The two spatial moments

Use the directed coordinate u from 0 to 1 on a segment of length L.
Let m be the mean signed intensity and a be three times its integral
against 2u − 1. Both moments describe position on a ray, distinct
from angular moments of the radiation field. For old values m₀, a₀,
incident P, exit O, x = χL, y = L/(c Δt), z = x + y and Q = qL, the
two integrated backward Euler equations are

    zm + O = P + Q + y m₀
    za/3 + O + P − 2m = y a₀/3.

Close with O = m + βa. Choose β to reproduce a constant plus an
exponential exp(−xu) at equilibrium. With w = (1 − exp(−x))/x,

    β = (w − exp(−x)) / [3(w − 2(w − exp(−x))/x)].

The transparent limit is one. Below unit depth use the power series
of numerator and denominator after cancelling a common x. The first
omitted terms for x ≤ 1 are bounded by 1/(18! × 20) and
3/(18! × 20 × 21). The stationary controls use independent 256-bit
integrals through x = 10¹⁸. The two stored numbers are ordinary
binary64 values. A production implementation would still need to
preserve the small increments currently held in rounding remainders.

## Two ways this method can fail

For a unit beam entering a dark transparent segment, backward Euler
with y = 8 gives O = −10/102 from the closure. The exact implicit
spatial solution gives exp(−8). We tested the nearest exit satisfying
O ≥ 0 and |a| ≤ 3m in **total** intensity units, with both balance
equations still enforced. In these units set H = P + Q + y m₀
and D = P + (Q + y(m₀ − a₀/3))/2. The allowed interval is

    max(0, H − zD) ≤ O ≤ H − zD/(1 + z).

An empty interval is recorded as failure. A nonempty interval alone
does not guarantee a positive reconstructed profile or causal transport.

* **Abrupt shutoff.** Suppress q in shells 1–90 after step 360. No
  resulting change can physically reach the surface by step 1021.
  The raw TR-BDF2 sweep violates positivity in 68 of 140 intervals.
  Applying the exit constraint leaves 67 affected intervals, including
  failures of the extrapolated TR state. Retrying just the failing
  intervals from their original state with backward Euler takes two
  retries and passes the moment checks. This is an offline sensitivity
  test. Compare to the unmodified source with the same two backward
  Euler intervals. The premature surface response relative to that
  control grows in magnitude from 2.72 × 10⁻⁹ to 4.10 × 10⁻⁷ on
  going from one to four steps per interval.
* **Transparent pulse.** Illuminate a dark unit path for a quarter
  crossing time, then turn the beam off. At 512 backward Euler steps
  per crossing, 42.49% of the pulse energy exits by the earliest
  physical arrival. The projected peak is 5.05 times the incident
  intensity. The energy error stays below 2 × 10⁻¹⁵ of the injected
  energy. The unprojected solution also goes negative. Conservation
  and positive mean intensity alone would miss the travel time error.

In [sweep.csv](sweep.csv) a retry is a diagnostic repeat of the whole
interval. The two integers separated by a dot in be_intervals identify
the starting snapshot and the one-based substep. Failed raw sweeps
continue solely to count failures. Only sweeps passing the moment
checks appear in the [comparison](response.csv).

## Finite-speed transport and profile compression

The [earlier characteristic method](../../../../../z19-ion-secant/characteristics/README.md)
translates piecewise linear profiles along each ray. With room for
four pieces per directed segment it reproduces the complete outgoing
transparent pulse exactly at 8, 32, 128 and 512 steps per crossing.
The same method on the cloud needs two distinct checks.

**Distinguish source sampling from compression.** Each characteristic
step holds the coefficients at their midpoint. Independently integrate
along the mean chords with the identical sequence of constant sources
and opacities. Average the observer's signal over the last substep
using orders four and eight. They agree to 2.3 × 10⁻¹⁶ relatively.
The table gives differences from that matched mean. The last column
compares the matched mean itself to the original linearly interpolated
continuous-angle reference.

| Steps per interval | Four pieces | Eight pieces | Sixteen pieces | Matched mean vs linear |
|---:|---:|---:|---:|---:|
| 1 | +1.034% | +0.000225% | — | −1.543% |
| 2 | +0.757% | +0.131% | — | −0.406% |
| 4 | −0.303% | −0.169% | +0.066% | +0.163% |

The two errors partly cancel. At eight pieces and four substeps the
direct difference from the original linear reference is just −0.00657%.
The coarse agreement at eight pieces does not persist on time refinement.

**Keep dark gaps.** The hard storage limit fails every abrupt shutoff
trial. The existing merger forbids combining an exactly zero excess
interval with an illuminated one. In some segments the number of
alternating intervals exceeds the capacity. The new offline
`reserve_fronts=true` option retains the minimum extra pieces required
when every adjacent pair alternates. The default retains the hard
limit. This option has no general bound for a sequence of pulses.
With a target of eight and four substeps the largest segment needs 53
pieces. At most 64 extra pieces are needed simultaneously across the
10,302 directed segments. The peak retained count is 69,461, about
2.12 MiB for strip values and endpoints at 32 bytes each, excluding
scratch, spare capacity and indices. This sweep took 3.67 s on one
core with 22.4 MB of cumulative allocations. For comparison, the simple
two-moment sweep on the original mesh took 0.054 s at one step per
interval. These standalone timings exclude coupled iteration.

**One exact causality test fails.** Seven of eight final flux pairs
agree exactly between the full and shutoff sources. At eight pieces
and four substeps the change is 2.93 × 10⁻¹⁴ fractionally. The
[face trace](merge.csv) finds the first difference after the second
substep following step 360, at the outer face of shell 91. Light had
travelled 2.642 × 10¹⁸ cm of the required 4.609 × 10¹⁸ cm. With
compression suspended for those two substeps all eleven exterior
faces agree exactly. The first outer surface difference appears on
the last substep starting at 432 and is −2.12 × 10⁻¹² fractionally.
Preserving dark gaps does not prevent a merge from changing a
previously illuminated part of the ray ahead of a perturbation.

The next comparison should protect the time of arrival of changes in
illuminated gas and measure the cost of the resulting history. Neither
trial is ready to replace the coupled evolution. The tests do not
establish restart equivalence, pressure work or the accuracy of the
gas response.

## Reproduction

Use the [same environment and solver H](../README.md#reproduction).
The original formal sweep and harmonic files must reproduce exactly.
The new audit writes the comparisons before returning status 2 for
the recorded causality failure. The commands verify that this failure
also reproduces. The last two columns in sweep.csv and paths.csv
are elapsed seconds and allocated bytes, which can vary.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/angular/delay/memory
(cd "$d" && shasum -a 256 -c inputs.sha256)
w=$(mktemp -d)
tar -xJf "$d/../../angles.tar.xz" -C "$w" medium.csv
tar -xJf "$d/../../../../background/survey.tar.xz" -C "$w" run100.csv
cp "$d/../prefix.sha256" "$w/"
xz -dc "$d/../history.csv.xz" > "$w/history.csv"
j=(julia --project="$H" --compiled-modules=existing --startup-file=no -t1 -O1)
"${j[@]}" test/test_ir_memory.jl
"${j[@]}" test/test_ir_characteristics.jl "$w/absorbing.csv"
"${j[@]}" test/test_ir_spatial.jl "$w/pulse.csv"
"${j[@]}" test/ir_escape_sweep.jl "$w/history.csv" "$w/original.csv"
cmp "$w/original.csv" "$d/../sweep.csv"
"${j[@]}" test/ir_harmonic.jl "$w/medium.csv" "$w/transfer.csv"
cmp "$w/transfer.csv" "$d/../transfer.csv"
"${j[@]}" test/ir_spatial_harmonic.jl "$w/medium.csv" "$w/modes.csv"
"${j[@]}" test/ir_spatial_sweep.jl "$w/history.csv" "$w/sweep.csv"
"${j[@]}" test/ir_escape_characteristics.jl "$w/history.csv" "$w/paths.csv"
"${j[@]}" test/trace_ir_escape.jl "$w/history.csv" "$w/merge.csv"
status=0
python3 -B test/check_ir_spatial.py "$d/.." "$w" "$w/report" "$w" || status=$?
test "$status" -eq 2  # the archived strict surface comparison fails
for file in "$w"/{modes,pulse,merge}.csv "$w/report/"*.csv; do
    cmp "$file" "$d/${file##*/}"
done
for file in sweep.csv paths.csv; do
    for folder in "$d" "$w"; do
        sed -E 's/,[^,]*,[^,]*$//' "$folder/$file" > "$w/$(basename "$folder").txt"
    done
    cmp "$w/memory.txt" "$w/$(basename "$w").txt"
done
```
