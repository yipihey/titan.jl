# What carries energy across the cooling shells?

[Initial comparison](../README.md) · [Pressure balance](../pressure.md) ·
[Earlier cloud](../../README.md) · [Parcel absorption](../../absorption/README.md)

The temperature inversion at face 136 recurs in the new calculation with
graded material transport. Run 105 and Run 106 are independent starts
at z = 19 on 202 and 101 shells respectively, both at solver 471c4992.
The earlier pair used d8a19c71. The new pair also uses compensated
atomic lines. The comparison between revisions does not isolate
an individual code change.

## Energy transport at the inversion

The four calculations share the sphere at 5.31439464 × 10¹⁶ cm.
On Run 105 the temperature ordering across it changes between steps
90 and 91. At 91 the outward convective luminosity is 1.111 × 10²⁹
erg/s. The next face carries 4.59 × 10²⁸ erg/s **inward**. Shell 137
receives both, so its heating exceeds shell 136's cooling. Across
shells 137 and 138 together the gain is 6.18 × 10²⁸ erg/s. The rest
of the power entering this pair leaves through face 138.

At that instant H₂ removes 8.81 × 10²⁴ erg/s from shell 136. The
line power absorbed by the continuum there is 1.57 × 10¹⁰ erg/s.
The gas loss already accounts for this return. Adding another
continuum source equal to the line loss would count energy twice.
The diagnosed turbulent exchange in that shell is +2.44 × 10¹⁸
erg/s. All are snapshot evaluations. They exclude time integration,
advection, mechanical work and the remaining gas and radiation sources.

[New powers](powers.csv.xz) · [Older powers](prior.csv.xz)

For each target time in seconds, take both bracketing checkpoints
or the single exact match. Preserve both words of each actual clock.
Use the inner and outer regions of coarse shells 68 and 69. On the
fine grid sum 135–136 and 137–138 over precisely the same radii.
The separate left_cell and right_cell rows show shells 136 and 137.
These overlap the region totals. Use mass-weighted temperatures
for the regions and the adjacent temperatures for the jump. The
coarse steps 49 and 50 span the entire comparison window on both
revisions. They give zero convective transport here. They cannot
rule out faster variations inside those steps.

Radii are in cm, mass in g, temperatures in K and all powers in erg/s.
Positive convective face power points outwards. Heating is the inner
power minus the outer. Each face is reconstructed from both adjacent
shells and checked against area times the exported parcel flux.
The error column propagates storage precision through the balance.
Positive H₂ gas loss cools. The independent luminosity differences
are summed from the origin, checked against every outer face and the
recorded escape. The IR excess is relative to aT_CMB⁴ using both
energy words at the adjacent shell. The gas column uses the
[neutral reference](../pressure.md) with Γ₁ = 5/3. Its magnitude
differs in normalization from the exported drive.

## Crossing the radiation temperature

At the probe epoch 8.49415 × 10¹² s the earlier calculation gives
90.35 and 87.00 K in the bracketing states of shell 136. Run 105
gives **56.28 and 53.68 K**. These intervals contain different times.
They show an earlier crossing on this run, without assigning either
temperature to the probe epoch itself.

| Step | Time (10¹² s) | Inner K | Outer K | Inner convective heat | Inner H₂ gas loss | Inner IR excess |
|---:|---:|---:|---:|---:|---:|---:|
| 112 | 8.494022 | 56.28 | 187.41 | −6.297 × 10²⁹ | +2.579 × 10²² | +2.696 × 10⁻¹⁰ |
| 113 | 8.494273 | 53.68 | 189.59 | −6.546 × 10²⁹ | −1.041 × 10²² | +2.696 × 10⁻¹⁰ |

The reported H₂ gas losses and the independently recorded luminosity
differences agree at exported precision in all sampled regions.
Both switch to heating in shell 136. At 113 convective cooling still
exceeds this heating by a factor of 6.29 × 10⁷. The separate continuum
return (−1.22 × 10¹⁰ erg/s) measures the change relative to the
continuum-only calculation, so its sign can be negative. It does
not represent the total continuum exchange. The IR energy is above
the background in both states. Imposing that lower bound on IR energy
would leave both unchanged. A gas temperature floor would hide the
failure and change the energy budget.

The refinement stopped normally at its diagnostic step limit of 130,
at 8.496768 × 10¹² s. The two adjacent temperatures reached 21.66
and 216.39 K. The gas in shell 136 still loses 1.615 erg g⁻¹ s⁻¹
by convection while gaining 1.72 × 10⁻⁷ erg g⁻¹ s⁻¹ from H₂. This
is a failed spatial refinement check. The last checkpoint SHA-256
is `b918000d784d7fa3d3e3684f0029e0a72da816f9e486373f89f10b8a0fcf194f`.
Use the [live monitor command](../README.md) with last step 130
to recover the endpoint rates. Several pauses for analysis affect
the measured wall times of this run.

## Would heat exchange strengthen the flux?

[Run 105](slopes.csv) · [Earlier refinement](prior-slopes.csv)

One factor in Titan's convective flux is particularly sensitive to
temperature. With unit enthalpy coefficient and arithmetic means
over the two cells, write F = ρ̄ w D K, with D the parcel density
deficit **after** radiative losses and K = T̄ c̄_P / δ̄. Freeze densities,
speed, composition and D. Lower the inner temperature by q kelvin
and raise the outer temperature by q times the ratio of the two
mR values. This conserves the internal energy of the neutral
monatomic gas used for this perturbation. It is a derivative at a
saved state. No parcel or stellar evolution equations are integrated.

For the [equilibrium estimate](../../README.md) write
x = 4aT³/(3ρR), δ = 1+x and c_P = R(3/2 + 3x + δ²).
Then dδ/dq = (3x/T) dT/dq and dc_P/dq = R(3+2δ) dδ/dq.
Sum the derivatives of the two cells before dividing by the
corresponding sums. The temperature, capacity and expansion columns
give the three signed terms in d ln K/dq, in K⁻¹. In the table
speed is in cm/s, K in erg/g and flux in erg cm⁻² s⁻¹.

| Step in Run 105 | Inner K | Outer K | Outer share of summed c_P | d ln K/dq (K⁻¹) |
|---:|---:|---:|---:|---:|
| 90 | 126.94 | 123.76 | 41.3% | −0.01090 |
| 91 | 123.54 | 127.01 | 49.0% | −0.00704 |
| 92 | 120.01 | 130.46 | 57.1% | −0.00287 |
| 93 | 116.40 | 134.03 | 65.2% | +0.00126 |
| 100 | 92.27 | 156.77 | 95.0% | +0.01381 |
| 105 | 76.41 | 170.52 | 99.0% | +0.01263 |

From step 90 through 114 at the sampled steps of Run 105, the
estimated flux using the measured speed and deficit differs from the
solver flux by at most 0.069%. This checks the temperature-dependent
factor at these states. Its derivative uses the neutral equilibrium
estimate, independent of the full solver's Jacobian.

In the earlier calculation the slope is negative at step 83 after
the inversion and positive by step 85. Both revisions show a way
for the equilibrium heat capacity to amplify an existing temperature
difference. The slope is still negative at the onset of the inversion.
The test excludes changes in buoyancy, pressure, speed and other
faces. It cannot give a growth rate of the coupled system or prove
that the assumed radiation response is physically realized.

## Reproduce the comparison

Use Python 3.12, h5dump and xz in the verification checkout. Set
`cloudF` to the [101-shell start](../README.md) evolved through
step 50, and `trial202` to its 202-shell companion through 114.
Set `w` to a fresh scratch directory. Extract the two verified
[earlier archives](../../README.md) into it to provide `review`.
The stored manifests identify the two local slices by their input
and checkpoint hashes. Paths and timing records may vary on other
machines. Only the small tables and hashes are duplicated here.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
g=docs/verification/infrared-recovery/cloud/nested/pulse/onset/transport
(cd "$g" && shasum -a 256 -c SHA256SUMS)
python3 -B -m unittest test_line_profiles test_nested_pulse test_cloud_prefix test_common_time
python3 -B scripts/cloud_slice.py "$cloudF" 0 50 "$w/cloud101"
python3 -B scripts/cloud_slice.py "$trial202" 0 114 "$w/mesh202"
python3 -B test/check_pulse_transport.py "$w/cloud101" "$w/mesh202" "$w/powers.csv" \
  8.478e12 8.490e12 8.49415e12
python3 -B test/check_pulse_transport.py "$w/review/cloud101" "$w/review/matched202" "$w/prior.csv" \
  8.478e12 8.490e12 8.49415e12
python3 -B test/check_pulse_capacity.py "$w/mesh202" "$w/slopes.csv" \
  --exchange 136 80 85 90 91 92 93 94 97 100 103 105 108 110 111 112 113 114
python3 -B test/check_pulse_capacity.py "$w/review/matched202" "$w/prior-slopes.csv" \
  --exchange 136 80 82 83 85 87 89 90 93 94 97 100 104 105 106 107 108
for name in powers prior; do xz -dc "$g/$name.csv.xz" | cmp - "$w/$name.csv"; done
for name in slopes prior-slopes; do cmp "$g/$name.csv" "$w/$name.csv"; done
```
