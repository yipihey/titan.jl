# Central dissociation and cloud-wide H₂ formation

At step 300, 4.336250 Myr, net H₂ destruction in the two innermost
shells amounted to 1.2733e27 molecules s⁻¹. The rest of the cloud
formed 9.9718e44 molecules s⁻¹. The two regions differ by almost
18 orders of magnitude. The [central shell](central.csv) alone
contains 3.424e−20 solar masses. No protostar had been identified.

| Step 300 | Centre | [Density peak](peak.csv), shell 41 |
|---|---:|---:|
| Temperature (K) | 2,282.80 | 714.44 |
| H nuclei (cm⁻³) | 8.012e8 | 2.574e9 |
| H nuclei bound in molecules, fraction | 0.017413 | 0.028718 |
| Net H₂ chemistry (molecules cm⁻³ s⁻¹) | −0.033201 | +0.001216 |
| Step / instantaneous chemical time | 4.351 | 0.0301 |

The central molecular fraction peaked within this sample at 0.022348
at step 295. Net destruction had already begun at step 290. See the
[transport decomposition](../transport/README.md) for the difference
between reaction rates and changes in the shell abundance. In the
[volume sums](integrated.csv) the connected central loss region first
included the second shell at step 296. Its outer radius at step 300
was 2.666e9 cm. Two shells do not resolve a dissociation front.

The reaction-only timescale at step 300 is about 6.66 years in the
first shell, compared with a 28.97-year step. The instantaneous rate
cannot be extrapolated over the step. Nonlinear kinetics and competing
transport make this a priority for an integrated refinement check.
The largest discrepancy between the sum of six signed channels and the
net rate was 1.066e−7 of the sum of absolute channel rates across
2,000 samples. Neutral three-body reactions including their reverse
contributed 93.97% of the total net formation at step 300.

## Independent reverse-rate check

Use ground-state neutral atoms with statistical weight four, including
nuclear spin. For a dilute ideal gas the ratio of squared atomic
number density to molecular density in equilibrium is

    K(T) = (π m_H kT / h²)^(3/2) × 16 / Z_H₂(T) × exp(−D₀ / kT).

The translational factor uses reduced mass m_H / 2. We retain Titan's
D₀ of 4.478007 eV. Given the [forward rate](../README.md) at fixed
composition, the reverse rate is forward times K n(H₂) / n(H)². We
recover n(H) from the H collider term k_H n(H)³. This checks the
detailed balance factor independently of the kinetics implementation.
It assumes ground-state H, neglects nonideal corrections and shares
the forward rate inputs. It does not validate the absolute forward
rate or the high-density limit.

The [first calculation](reverse.csv) sums the [258 EOS levels](dunham.csv)
using their stored energies and degeneracies. Over steps 281–300 its
signed neutral rate differed from the exported value by at most
3.74e−8 of forward plus reverse. The second uses all 302 levels in
the pinned RACPPK states file, with the same energy zero. Both predict
a sign change between steps 289 and 290. At step 300 the reverse rate
increases from 0.033213 to 0.033369 molecules cm⁻³ s⁻¹ using the full
table, a 0.471% shift. The reverse_ratio column is the EOS-based reverse
rate divided by the table-based rate. These checks keep the gas fixed.

The [dilute partition function comparison](partition.csv) finds
Z_EOS / Z_full of 1.02080 at 4,000 K and 1.04785 at 6,000 K. The
previous documentation gave the opposite ordering. The two level
lists have different excitation energies as well as different lengths.
The comparison uses all bound levels for thermodynamics. The [line
calculation](../../../../../../h2/README.md) still evolves its selected
63 states. The pilot did not switch tables.

## Radiation, forces and cost

Over 20 checkpoints and 231 transitions the [largest absolute bound](depths.csv)
for an individual line was 0.33015. Line 23 had systemic depth 0.11163
on a diameter at step 300. The [whole-grid net line loss](heat.csv)
was 8.0800e34 erg s⁻¹. Check optical depths again as the cloud contracts.

At step 300 the [pressure moment](forces.csv) over the inner 65 shells
was +0.8911 in units of the magnitude of the gravity moment. Advection
contributed −0.1726 and the net was −0.2816, with outward positive.
That fixed region enclosed 9.93 solar masses. The [solver](../../solver.csv)
advanced 523.60 years across steps 291–300 in 599.44 solver seconds,
using 6,490 GMRES iterations, three Newton rejections and no error
rejections. This cost cannot be extrapolated to later phases.

## Faster central dissociation

The files include a second interval covering steps 301–310. The
statistics above use steps 281–300 only. At 310 the central temperature
was 2,804.23 K and the molecular fraction had dropped to 0.00070673.
The density maximum was in shell 40, at 725.59 K with molecular
fraction 0.040220. The four innermost shells had net destruction
of 5.838e27 molecules s⁻¹, against net production of 1.555e45
molecules s⁻¹ in the rest of the cloud.

The ratio of step duration to the chemical time reached 285.70
at the centre but only 0.03769 in shell 40. The central ratio uses
the reaction-only endpoint rate. It measures neither the timescale
of the coupled problem nor the change in the saved molecular
fraction. In fact the central abundance fell by 37.6% from 309
to 310. Resolving this cancellation requires checking both stages
against smaller steps, as in the [earlier transport
experiment](../transport/refine/README.md).

The systemic depth of line 23 reached 0.17948. The upper bound for
any individual line was 0.53121 at step 310. For the inner 65 shells
the normalized pressure, advection and net moments were +0.8740,
−0.1761 and −0.3021. This region still has substantial inward
acceleration. Its outer face now encloses 11.19 solar masses.

## Central heating and timestep loss

The [matched-time study at 310](refine/README.md) measures the
cancellation using both accepted stages. In steps 311–320 the
central ratio of timestep to chemical time peaked at 751 at step
313, then fell to 40 at 320 as the steps shortened. At 320 the
[central abundance](central.csv) was 1.9364e−5. In contrast,
[shell 40](peak.csv) was still forming H₂, with x = 0.045834.

| Interval | Simulated years | Solver seconds | GMRES iterations | Newton retries | Error retries |
|---|---:|---:|---:|---:|---:|
| 301–310 | 289.663 | 460.37 | 5,282 | 0 | 0 |
| 311–316 | 93.132 | 438.66 | 4,740 | 1 | 1 |
| 317–320 | 3.327 | 448.28 | 5,074 | 4 | 0 |

The [solver](../../solver.csv) halved the accepted duration on
each of steps 318–320 after a Newton retry. Over steps 317–320,
[central convective heating](centre.csv) rose from 210 to 1,064
erg g⁻¹ s⁻¹ while net local line cooling fell from 1.46 to 0.785
in the same units. Central density fell while temperature rose.
The radiation temperature inferred from the group energies was
94.3 K at 320, compared with 3,377.5 K in the gas. The [earlier
parcel study](../../../../../freefall/heating/README.md#frozen-parcel-response-and-velocity-balance)
identified a sensitivity to using equilibrium radiation terms in
the convective response. The current endpoints motivate a check
of that response and nonlinear residuals at both stages. They
cannot identify the cause of the retries.

At 320 the [first shell](heat.csv) contained 3.56e−20 solar masses.
Its instantaneous convective heating was 1,355 times its line loss.
Inside the half-density region of 66 shells, the net convective
contribution was only 1.10e−6 of the line loss. On the [fixed
65-shell region](forces.csv), pressure contributed +0.8671 and
advection −0.1764 in units of the gravity magnitude. The net moment
was −0.3092. The [systemic depth](depths.csv) of line 23 was
0.21609 and the maximum absolute bound was 0.63986. The cloud
still had no identified protostar.

## Rapid heating of the innermost shell

Steps 321–330 advanced 0.45724 years in 513.09 solver seconds,
with 4,536 GMRES iterations, five Newton retries and three error
retries. The [central heating](centre.csv) from convection rose
from 1,064 erg g⁻¹ s⁻¹ at 320 to 203,813 at 330. Net local H₂
line cooling fell from 0.7853 to 0.0947 in the same units.
The [first interior face](face/README.md) has a nearly cancelling
convective flux. Its velocity is strongly influenced by transport.

The central temperature rose by 581.9 K as central density fell by
14.6%. Shell 40 remained the density peak and warmed by only 0.026 K.
The [pressure moment](forces.csv) over 65 shells changed from
0.867114 to 0.867079 relative to gravity. At 330 the first shell
contained 3.04e−20 solar masses. Over the 66 shells inside the
half-density contour, the [net convective term](heat.csv) was
cooling with magnitude 5.60e−7 times the H₂ line loss. Neither
the hot central cell nor the shorter timesteps establish protostar
formation.

## Heating faster than the pressure response

The [energy and momentum analysis](acoustic/README.md) covers steps
310–350. At 350 the central temperature reaches 7,101 K as the
density falls. A large inward convective flux heats this shell.
At step 346 the net molecular rate turns positive as the H⁻
channel overtakes neutral dissociation. At 350 the [central
molecular fraction](central.csv) is still just 2.346e−7, compared
with 0.04586 in the [densest shell](peak.csv).

The [reverse-rate check](reverse.csv) now isolates excitation of
neutral atomic hydrogen. We use the same 50 states as HI_DATA in
the dilute limit, with weights 4n² and excitation energies
13.59843449 (1 − 1/n²) eV. Holding the EOS H₂ levels fixed,
multiply the ground-state reverse rate by (Z_H / 4)² for the
two H atoms. At step 350 this reduces the absolute discrepancy
relative to forward plus reverse from 2.014e−5 to 1.56e−8.
The maximum with excitation over steps 281–350 is 4.34e−8.
The columns for the ground-state comparison are retained. These
diagnostics leave the solver and its table choices unchanged.

The [last accepted step](acoustic/README.md#numerical-stop) extends
the chemistry audit through 377. The ground-state neutral approximation
then misses 2.47% of the gross neutral rate. With excitation included,
the largest absolute discrepancy over 281–377 is 1.95e−7 or less.
This compares one reversible channel. The [central net rate](central.csv)
is dominated by the H⁻ channel at this endpoint. A check of neutral
detailed balance alone cannot establish the accuracy of this state.

## Reproduction

Use the [pilot](../../README.md), solver 601792e, analysis a409c9e and
Python 3.11+ with h5dump. LINES and PART must be fresh directories.
Use the [pinned tables](../../../../../../h2/tables.toml). Compare the
digest for each optical depth record with [the manifest](../../prefix.sha256).

```sh
python3 -B test/test_cloud_chemistry.py
python3 -B test/test_cloud_dissociation.py
python3 -B scripts/cloud_chemistry.py "$RUN" 281 377 > central.csv
python3 -B scripts/cloud_chemistry.py "$RUN" 281 377 --zone peak > peak.csv
python3 -B scripts/cloud_chemistry.py "$RUN" 281 377 --zone integrated > integrated.csv
python3 -B scripts/cloud_centre.py "$RUN" 310 377 > centre.csv
python3 -B scripts/cloud_heat.py "$RUN" 281 377 > heat.csv
python3 -B scripts/force_window.py "$RUN" 281 377 --shells 55 60 65 > forces.csv
julia --startup-file=no -O0 -t1 --project="$SOLVER" scripts/line_depths.jl "$TABLES" "$LINES" "$RUN" 281 377
julia --startup-file=no -O0 -t1 --project="$SOLVER" scripts/h2_partition.jl "$TABLES" "$PART"
python3 -B scripts/cloud_dissociation.py "$TABLES" "$PART/dunham.csv" central.csv > reverse.csv
```
