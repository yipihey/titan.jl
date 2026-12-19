# Heat transport through the CMB temperature

The [onset analysis](onset/README.md) follows the density reversal and
the location of maximum convective cooling before the crossing. It also
compares the first 12 steps on both grids with revised material transport.

The [matched grids](../README.md) have a shared face at
5.31439464 × 10¹⁶ cm. On 202 shells the inner neighbour, shell 136,
cools through 54.5 K between steps 104 and 105. The radiation field in
that shell remains **above** the CMB. Shell 137 heats up. The temperature
inversion begins much earlier, between steps 82 and 83 at about 128 K.

![Temperatures and convective heating at the affected face](pulse.svg)

| Step | Inner K | Outer K | Inner convection | Outer convection | Inner H₂ loss |
|---:|---:|---:|---:|---:|---:|
| 94 | 87.00 | 160.69 | −0.447 | +0.347 | +2.79 × 10⁻⁶ |
| 104 | 56.01 | 186.54 | −0.736 | +0.575 | +3.66 × 10⁻⁸ |
| 105 | 53.25 | 188.85 | −0.757 | +0.593 | −2.62 × 10⁻⁸ |
| 108 | 45.47 | 195.40 | −0.813 | +0.640 | −1.25 × 10⁻⁷ |
| 133 | 9.74 | 226.40 | −0.905 | +0.735 | −1.73 × 10⁻⁷ |

Rates are instantaneous erg g⁻¹ s⁻¹. Positive convection heats and
positive H₂ loss cools. The latter includes the return from absorption
by the continuum. Each shell exchanges heat at two faces and has its
own mass. The two specific heating rates need not cancel. The analysis
recovers the common face power independently from both shell luminosities
and heating rates, then checks it against the exported face flux.

The fractional IR excess at shell 136 is about 2.70 × 10⁻¹⁰ at the
crossing. The minimum over all shells is nonnegative at every checkpoint
sampled. We subtract the initial bath using both stored parts of the
group energy. A lower bound on that energy would have no effect in these
states. A gas temperature floor would supply unaccounted energy while
the convective flux continues. See the [outer radiation balance](../../transfer/precision/ledger/storage/run99/boundary/README.md)
for a separate check during early accretion.

I paused the 202-shell diagnostic at the first saved temperature below
10 K, verified the archived state and interrupted the worker to release
its memory. The supervisor records this deliberate interruption as a
failure. Step 132 still had 10.40 K. At 133 the inferred capacity exceeds
the equilibrium estimate by 1.23%. The IR excess in the coldest shell
is the largest in the entire profile. Its gas temperature has left
the range of the HD cooling fits in `src/kinetics/PrimordialNet.jl`,
which evaluate the coefficients at 10 K below that point. This is a
record of a failed refinement test. It should not be used as a physical
prediction of gas temperature or molecular abundances.

## Why examine the convective response?

At step 94 the speed at this face is 3.35 cm s⁻¹. Dividing the
outward heat flux by the speed gives 33.7 times the mean evolved
radiation energy density and 70,257 times the mean ρ kT / m_H of
the adjacent shells. These scales are diagnostics, not bounds on
enthalpy. The model predicts a fractional temperature contrast of
4.53 × 10⁻⁶ and a linear density deficit of 0.516. The integral of
2w/ℓ by trapezoids over all accepted snapshots at this fixed face
is only 4.34 × 10⁻⁶. This measures the local crossing rate integrated
in time. It does not follow a moving parcel.

In solver `d8a19c71`, `src/hydro/ZoneResponse.jl` uses the evolved radiation
stress for the ambient pressure gradient but equilibrium radiation at gas
temperature for parcel derivatives and heat capacity. The large linear
density perturbation and enthalpy contrast warrant testing that approximation
in the dilute limit. Temperature inversion alone is insufficient to reject
a buoyancy model. These diagnostics do not isolate the trigger or close the
full stage energy budget. No convection, transport or floor change was made.

### Is the large response consistent with equilibrium radiation?

[Capacity comparison](capacity.csv) · [Earlier controlled replays](../../../../z19-ion-secant/199/cold/pressure/replay/README.md)

Invert the published face flux using the configured unit enthalpy
coefficient. With bars for arithmetic means across the face, the
inferred heat capacity is (F/w)/(ρ̄ T̄ θ). The inferred expansion
coefficient is the linear density deficit divided by θ. Only use
resolved nonzero contrasts.

For an independent scale, count the H and He mass fractions as neutral
atoms with specific gas constant R. Ignore molecules, ionization and
changes in composition for this estimate. At fixed pressure with
P = ρRT + aT⁴/3, the expansion coefficient is δ = 1 + 4aT³/(3ρR).
The heat capacity is 3R/2 + 4aT³/ρ + Rδ². Compute these per shell
before taking the arithmetic mean, since the hot side dominates.
For neutral gas alone the corresponding heat capacity is 5R/2.

At step 105, in erg g⁻¹ K⁻¹, the inferred capacity is 3.309 × 10¹⁸,
the equilibrium estimate is 3.285 × 10¹⁸ and the neutral gas scale is
1.677 × 10⁸. Both inferred coefficients are within 1% of the equilibrium
estimate at all sampled steps from 85 to 108. At step 55 they differ
by about 25%. This explains the amplification during the inversion
without invoking extra transport of CMB photons. It does not establish
that radiation actually equilibrates in a parcel. Substituting the
neutral value in just the flux would leave the other derivatives and
driving rates inconsistent.

The [parcel absorption benchmark](absorption/README.md) compares
the radiative response of these same shells with the accreting core.

### Resolution

On 101 shells, steps 49 and 50 bracket the fine-grid crossing in time.
The gas just inside the common face is at 159.20 and 157.20 K and the
face speed is zero at both samples. The long coarse timestep could miss
an excursion. These runs do not establish spatial convergence.

[101 history](cloud101.csv) · [101 samples](cloud101-samples.csv) ·
[202 history](matched202.csv) · [202 samples](matched202-samples.csv)

## Reproduction

From the verification checkout with Python 3.12 and HDF5 tools.
The [archive](states.tar.xz) and [extension through 133](extension.tar.xz)
retain the emitted profiles, pinned histories
and selected HDF5 snapshots. Logarithmic profile data use Float32. Sample
temperatures and radiation contrasts use the checkpoints.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
g=docs/verification/infrared-recovery/cloud/nested/pulse
w=$(mktemp -d)
(cd "$g" && shasum -a 256 -c inputs.sha256)
tar -xJf "$g/states.tar.xz" -C "$w"
tar -xJf "$g/extension.tar.xz" -C "$w"
python3 -B test/check_nested_pulse.py "$w/review" "$w/out"
python3 -B test/check_pulse_capacity.py "$w/review/matched202" "$w/out/matched202-samples.csv" "$w/out/capacity.csv"
python3 -B test/plot_nested_pulse.py "$w/out/matched202.csv" > "$w/out/pulse.svg"
for f in "$w/out/"*; do cmp "$f" "$g/${f##*/}"; done
```
