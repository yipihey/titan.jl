# Collapse at comparable peak densities

The [equal-time comparison](../matched/README.md) found central
temperatures of 3,959 K in the pilot and 1,006 K in the first-law trial.
Their peak densities differed by a factor of 5.82. A different comparison
asks when the pilot first reaches the peak density of trial step 239,
1.5091254036110263e−15 g cm⁻³. The pilot crosses between steps 283 and 284,
about 2,640 to 3,120 years before the trial endpoint. Its centre is
1,067 to 1,141 K at those two steps. At step 284 its peak density is
1.97% above the target and its central convective heating divided by
H₂ loss is 1.055, close to the trial's 1.043.

The large difference at the same clock time therefore depends strongly
on the progress of contraction. A central temperature difference persists
at similar peak density. These are independent experiments. Changes in
the initial transient, adaptive timesteps and parcel response all affect
the later state.

## The next factor of three in density

The target for this table is the peak at first-law step 248,
4.769788789213835e−15 g cm⁻³. Each row gives the two consecutive saved
endpoints bracketing the target. The shell, peak temperature and pressure
moment are for the upper endpoint. Density is in units of 10⁻¹⁵ g cm⁻³.

| Calculation | Steps | Peak densities | Central T (K) | Peak shell | T there (K) | Pressure / inward gravity |
|---|---|---|---|---:|---:|---:|
| [Pilot](../../../../../../README.md) | 293–294 | 4.699–4.863 | 2,006–2,049 | 41 | 709 | 0.893 |
| [First law](../README.md) | 247–248 | 4.455–4.770 | 1,608–1,670 | 41 | 706 | 0.895 |
| [Face opacity](../../opacity/README.md) | 252–253 | 4.733–4.964 | 2,015–2,075 | 41 | 709 | 0.893 |
| [α_t = 0.01](../../matched/README.md) | 255–256 | 4.678–4.975 | 708–710 | 1 | 710 | 0.892 |

Temperatures in the densest gas differ by only 4.1 K across the four upper endpoints.
The reduced diffusion trial has its maximum at the centre. Its central
convective power divided by the H₂ loss is 0.000379, compared with
1.021–1.023 for the other three runs. These local endpoint powers omit
compression, chemistry, continuum radiation and gas transport.
The pressure and net moments through shell 65 remain similar. This does
not constrain the pressure gradient on the first interior face. The
continuation is still in cloud collapse. The data cannot select a physical
diffusion coefficient or establish convergence.

## When the first-law trial reaches the pilot peak

Reverse the comparison. Take the pilot peak at step 330,
8.785308743175127e−15 g cm⁻³, as the [target](pilot330.csv).
The trial first crosses between steps 260 and 261, 2,709 to 2,740
years after the pilot endpoint. The trial peak densities are 1.12%
below and 2.86% above the target. The pilot and trial both peak in
shell 40. Their central gas differs strongly even though their peak
temperatures and regional pressure moments are close.

| Quantity | Pilot 330 | First law 260 | First law 261 |
|---|---:|---:|---:|
| Peak T (K) | 730.7 | 728.1 | 729.9 |
| Central T (K) | 3,959 | 2,397 | 2,460 |
| Central density (g cm⁻³) | 1.587e−15 | 2.593e−15 | 2.629e−15 |
| Central 2 n(H₂)/n_H | 1.734e−6 | 0.008714 | 0.005551 |
| Central convective heating (erg/s) | 1.232e19 | 1.701e16 | 1.203e16 |
| Central H₂ loss (erg/s) | 5.725e12 | 1.557e16 | 1.078e16 |
| Pressure / inward gravity | 0.859 | 0.861 | 0.859 |
| Net / inward gravity | −0.300 | −0.296 | −0.298 |

The [central H₂ rates](sources/README.md) separate chemistry, mixing
and gas motion at the saved endpoints. The two central power ratios
at trial steps 260 and 261 are 1.093
and 1.117. At the pilot target the ratio is 2.15 million. Both
stronger heating and weaker H₂ emission contribute. The central
molecular fraction in the trial already falls by 36% across the
bracket. Following this transition requires finer time sampling.
The comparison does not demonstrate that the trial avoids the
instability or that either central state is physically resolved.

## Reading the measurements

The [first CSV](brackets.csv) contains two rows per target and run. The four
decades locate the approach to the inversion. The intermediate targets
sample the heating phase and the two exact trial peaks connect the
comparison to saved checkpoints. The script scans every published frame
in order from zero. A Float32 log profile below the rounded log target
can be skipped. A candidate including a rounded tie must meet the target
in the checkpoint itself. Both bracket endpoints are checked against
the profile, clock, configuration, initial fields and grid. Peaks use
the first maximizing shell in Float64. Shell numbers start at one,
radii denote outer faces and xH2 is 2 n(H₂)/n_H.

The reported times are saved clocks. Both rows of each bracket
use the accepted duration from its upper checkpoint for `dt_s`.
At late times the precision of absolute timestamps matters. For
example, first-law step 358 has a 0.0121294 s duration and changes
the saved time by 0.015625 s. Subtracting timestamps would overstate
that duration by 28.8%. This example comes after the crossings
tabulated here. The largest relative duration correction across
these tables, [time refinement](../../matched/time/density.csv) and
[continued collapse](../../matched/late/crossings.csv) is 4.38e−8.
The accepted bracket duration divided by
√(3π / (32 G ρ_target)) compares sampling with the pressureless,
uniform sphere free-fall time. This reference ignores support and the
halo. It gives no error bound. In particular, trial step 202 spans 1.96
of these times as the peak rises from 9.78e−18 to 1.23e−17 g cm⁻³.
The explorer shows 2.17 at this step because its reference density
is the saved endpoint peak. The CSV uses the same target density for
all runs. The endpoints cannot resolve a crossing and reversal inside a step.
There is no interpolation of temperature, chemistry or forces.
The [step 202 replay](refine/README.md) tests this long step with
two, four and eight subdivisions of the same time interval.

Pressure and net use signed acceleration moments weighted by face radius
and dual gas mass through shell 65, normalized by the inward gravity
moment as in the [equal-time budgets](../matched/regions.csv). The
region ends at 1.32514e16 cm in every run. Negative outer velocity
indicates inflow. Positive central convection adds heat. Positive H₂
loss removes heat. A zero denominator leaves the ratio blank.

### Gravity and enclosed mass

Titan solves for enclosed mass alongside the shell densities. At each
interior face, acceleration reconstructed with the checkpoint mass and
an independent integral of the halo density must equal the exported
value after Float32 rounding. This held at all sampled endpoints.
A second check uses the sum of density times shell volume instead.
The CSV gives the signed largest relative difference in enclosed mass,
(stored − integrated) / integrated, its face, and the count and first
face where the second acceleration check fails.

At reduced diffusion step 255, face 8, the enclosed masses are
3.0399425673104704e16 and 3.039942572352047e16 g. The integrated
prediction rounds one Float32 spacing away from the saved acceleration.
This was the only such face in the first CSV. In the later
pilot-330 comparison, two faces differ at reduced diffusion step 267.
The largest relative mass discrepancy across both tables is −8.563e−9
at face 2 of step 267.
The original density-based check in compare_cloud_forces.py still
fails on both affected frames. No mass, acceleration or acceptance tolerance
was changed.

## Reproduce

Use Python 3.12, h5dump and the original run basenames. HERE is this
directory and OUT is a fresh output file. The pilot and reduced
diffusion use 601792e, the first-law trial 341bbab and the opacity
trial a2b2b48. The declared diffusion variation permits only α_t to
differ in the configuration. Source revisions also differ.

```sh
set -e
python3 -B scripts/cloud_prefix.py "$RUN" 377 "$HERE/../../../../../.."
python3 -B scripts/cloud_prefix.py --at-least "$TRIAL" 261 "$HERE/../adiabat"
python3 -B scripts/cloud_prefix.py "$FACE_RUN" 348 "$HERE/../../eddy348"
python3 -B scripts/cloud_prefix.py --at-least "$LOW" 273 "$HERE/../../alpha273"
python3 -B scripts/cloud_density.py "$RUN" "$TRIAL" "$FACE_RUN" "$LOW" \
  --vary-diffusion --shell 65 --density 1e-18 1e-17 1e-16 1e-15 \
  1.5091254036110263e-15 2e-15 3e-15 4e-15 4.769788789213835e-15 > "$OUT"
cmp "$OUT" "$HERE/brackets.csv"
python3 -B scripts/cloud_density.py "$RUN" "$TRIAL" "$FACE_RUN" "$LOW" \
  --vary-diffusion --shell 65 --density 8.785308743175127e-15 > "$OUT.330"
cmp "$OUT.330" "$HERE/pilot330.csv"
PYTHONPATH=test python3 -B -m unittest test/test_cloud_density.py test/test_force_window.py
```

In the explorer, select the first-law trial at step 239 and overlay
the pilot by nearest log peak density. This selects pilot step 284
with offset +0.00847 dex. Nearest matching can choose either side of
a bracket or a different visit to a density. The browser test uses
the saved Float32 profiles directly to check every horizontal coordinate,
the match, the offset and seeking by touch.

```sh
node test/explorer_density.cjs "$FIRST_LAW_URL" "$PILOT_RUN_ID"
```
