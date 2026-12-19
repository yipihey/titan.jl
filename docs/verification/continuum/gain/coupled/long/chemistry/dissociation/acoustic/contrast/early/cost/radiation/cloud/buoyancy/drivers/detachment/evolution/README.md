# Convection after restoring low-temperature detachment

Run 41 evolves the original Run 36 cloud with the [paired rates](../)
from step zero. This is a sensitivity experiment. Neither its initial
inversion nor its convective transport is suitable for a flagship run.
No gas state was repaired. The solver revision is
`b0a6fed648c361d5e8af2ed5c9143129ec2114c0`.

## Timing and direction of heat flow

[Initially](shared.csv) the gas, mesh and radiation moments agree.
Recomputed H₂ level populations differ by at most 4.70e−38 in absolute
value. At [step 19](shared19.csv), 8.863351280212402e9 s, the maximum
temperature difference **between runs** is 1.46e−10 K or less.
Within Run 41 shells 83 and 84 already differ by 20.1 K. Step 20
lands at different times in the two histories. Compare at physical
times only.

At 2.93748982715546e10 s (step 33), the [donor](donor.csv) has
960.1 H nuclei cm⁻³, x(H₂) = 0.001076 and an H⁻ channel source of
8.63e−16 H₂ molecules cm⁻³ s⁻¹. The old runaway molecular source
is absent over this interval. The temperature split keeps growing.

| Shell | Mass (g) | T (K) | Convection | H₂ lines | Net |
|---|---:|---:|---:|---:|---:|
| 83 | 5.966e33 | 17.63 | −1.39777 | +1.86e−7 | −1.43771 |
| 84 | 1.858e34 | 230.62 | +0.44889 | −3.14e−4 | +0.44739 |

[Instantaneous rates](energy.csv) are in erg g⁻¹ s⁻¹ with heating positive.
Net includes other terms, notably −0.04004 in radiation exchange in
shell 83. The mass-weighted convective terms cancel to rounding. Energy
conservation alone cannot detect this problem.

[Face 83](faces.csv) carries 8.33903e33 erg s⁻¹ outward at only
36.28 cm s⁻¹ turbulent speed. Using a common response frequency
at that face gives 8.34337e33 erg s⁻¹, a change of 0.052%.
The linear fractional density deficit is 1.212, outside the regime
where it can represent a positive parcel density. The [parcel
derivatives](response.csv) and the [independent shell check](check.csv)
are retained. Neither a frequency change alone nor the restored
chemistry resolves the [transport failure](../../). This result
does not establish a lower density cutoff or a replacement model.

## How far could convection travel?

The [speed integral](travel.csv) starts at saved step 1. Integrating
the face speed w by trapezoids gives 5.33e11 cm by step 33, only
6.55e−7 of the half mixing length ℓ/2 used in the temperature
contrast. Both runs start with w = 0. Even holding the first recorded
speed through the omitted first 2e6 s would add only 4946 cm.
The face speed is a turbulent velocity scale. This integral compares
scales at one fixed radius and cannot track a material parcel.

The implemented flux is ρ w Δh with Δh = c_P T θ. Here θ is the
fractional parcel temperature contrast including losses. Dividing
out ρ w isolates the heat assigned per transported gram. At step 33
Δh is 5.813e15 erg g⁻¹. A translational enthalpy scale for the gas,
(5/2) times mean gas pressure divided by mean density, is 2.434e10
erg g⁻¹. This comparison excludes radiation, internal excitation and
binding. It is a diagnostic scale, not an energy ceiling.

At step 1 the ratio is already 1.69e5 in [both runs](../../../travel.csv).
The linear density deficit is already 1.217. Turbulent speed builds
slowly while the thermodynamic contrast uses the full mixing length
immediately. A future model needs to justify **both** the radiation
carried with a parcel and how the contrast develops from rest. A
density threshold would leave these two questions unanswered.

Mass and heat columns integrate 4πr²ρw and the actual convective power
by the same trapezoids. They estimate a transport scale and endpoint
quadrature only. They do not measure net advected mass or replace
the integrator's stage weights in an energy audit.

## Which side sets the heat per gram?

Keep the full, coupled isobaric derivative in each shell. Write
δ = −d ln ρ / d ln T and E = aᵣT⁴ at the **gas** temperature. In
dh = de − (P/ρ) d ln ρ the equilibrium radiation contributions are

    c_direct    = 4 E / (ρ T)
    c_expansion = (4/3) E δ / (ρ T)

The first is the temperature derivative at fixed density. The second
includes dilution of E/ρ and pressure work with P_rad = E/3. Evaluate
each term independently on both sides, then take the same arithmetic
mean as the solver and multiply by T_face θ_face to obtain erg g⁻¹.
The [table](travel.csv) gives these two terms, their contribution from
the outer shell alone and the remainder of Δh. The outer contribution
overlaps both terms. The remainder still uses the coupled density
response. It cannot predict what a gas-only calculation would do.

| Step | Direct / Δh | Expansion / Δh | Outer radiation / Δh |
|---|---:|---:|---:|
| 1 | 6.84e−6 | 0.999815 | 0.313810 |
| 19 | 7.92e−6 | 0.999781 | 0.473547 |
| 33 | 4.15e−6 | 0.999915 | 0.999919 |

The receiving shell first supplies more than half of Δh through
its radiation derivative at step 20. By step 33 nearly the entire
contrast comes from that hotter side. The large term is the density
response assigned to equilibrium radiation. This is a decomposition
of a coefficient in the convection model. It does not describe photons
crossing the face or identify a comparable flux in the transported
radiation field. The [independent local transport probes](../../wave/)
test the equilibrium assumption on Run 36.

## Can that warm parcel exist at fixed pressure?

Test the positive temperature fluctuation D = T_face θ used in the
enthalpy flux. Apply that same increment to each shell separately,
because the face coefficient averages derivatives evaluated at two
different states. For the parcel's equilibrium radiation assumption,
the required fraction of that shell's gas pressure is

    q = (E_eq / 3P_gas) [(1 + D/T_shell)^4 − 1].

Here E_eq is the equilibrium radiation energy density at T_shell.
Even allowing the gas pressure to vanish, q > 1 precludes that warm
fluctuation at fixed total pressure. This necessary condition uses
no chemical derivatives. It tests each local expansion point in the
closure. It does not imply negative gas pressures in the evolved
shells, which have a separate transported radiation field.

At step 1, D = 0.00051466 K gives q = **1.151** inside and **0.776**
outside. At steps 1–19 the inner shell fails this test. At steps
21–33 the outer one fails. See the [paired-rate table](pressure-budget.csv)
and [original-rate comparison](../../../pressure-budget.csv). These
are tests of the warm perturbation on both sides, without assuming
that a descending parcel is hotter than its environment.

### Isolate the assumed travel distance

Keep the recorded velocity, local gradients, losses, heat capacities
and gas history. Start at zero contrast at step 1. Integrate the
signed contrast per unit distance D/(ℓ/2) times w over time, using
trapezoids. This gives the column built_K. Replacing only D by this
integral in 4πr²ρ w c_P D gives the second heat integral. No cap,
reset, saturation or extra thermal relaxation is applied.

| Run 41 at step 33 | Full distance | Accumulated distance |
|---|---:|---:|
| Temperature contrast (K) | 4.1604e−4 | 3.7594e−10 |
| Outer pressure fraction q | 1.0401 | 9.3981e−7 |
| Outward heat since step 1 (erg) | 9.6653e43 | 3.7397e37 |

Neither local pressure fraction exceeds 9.40e−7 in the distance
integral through step 33. This isolates startup sensitivity on a
fixed face. A different heat flux would change the entire history.
These integrals are endpoint estimates, not a simulation with
feedback or a proposed evolution law. The test leaves unresolved
the validity of the radiation response and of pressure balance
during rapid motion.

## Does the pressure problem occur elsewhere?

The pressure replay checks **all 99 interior faces** at steps 1–33.
Of 3267 samples, 1507 have nonnegative contrast and 1488 of those
also have positive speed. Every inner (19) and outer (13) pressure
excess occurs at face 83. All 33 linear deficits there exceed 1.
These tests differ at step 20. The linearized density derivative
also includes the chemical response.

The separate explorer replay of Run 41 has a **Warm parcel** plot
under Convection. Probe zone 83 to see its outer face. Each curve
applies the same warm perturbation to one of the neighbouring shells.
Negative contrasts and the surface are unavailable. A large value
alone need not imply heating. Inspect the velocity and flux too.
Replay profiles are stored as Float32. The check below independently
evaluates the pressure difference with 80 decimal digits of precision
and compares the exported values, including unavailable entries.

```sh
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/cloud_contrast.jl "$RUN41" "$HERE/history/prefix.sha256" "$ALL" 1 33 --pressure
python3 -B scripts/parcel_profiles.py "$ALL/contrast.csv" "$RUN41" 1 33 "$REPLAY" "$HERE/history/prefix.sha256"
python3 -B test/check_parcel_profiles.py "$RUN41" "$ALL/contrast.csv" "$REPLAY"
node test/explorer_parcel.cjs "$VIEW" "$REPLAY" "$HERE/pressure-budget.csv"
```

ALL and REPLAY must be new directories outside the run. VIEW selects
the saved REPLAY in the explorer. The 375-pixel browser check compared
66 pressure values to the independent shell replay, checked the
missing surface and exported the last profile through the public route.

## Later donor temperatures

The [energy ledger through step 128](end128/) separates the
decrease in hydrogen ionization energy from the temperature drop.
The gas continues to cool as the simulation slows dramatically.

At step 44 (964.55 yr) the [donor](donor44.csv) has cooled to 2.47 K
and the [receiver](receiver44.csv) has warmed to 235.49 K. The donor
H₂ fraction remains 0.001076. The prescribed CMB boundary is 54.5 K.
It imposes a radiation field, not a lower limit on gas temperature.
No temperature floor has been applied. These later chemistry profiles
extend the record beyond the face replay, which ends at step 33.

## Reproduce

From the analysis checkout set RUN36 and RUN41 to the run roots,
SOLVER to the Run 41 checkout HERE to this report directory and OUT to a new directory. The
[history](history/) pins checkpoints 0 through 33. The [extended
manifest](through44.sha256) also covers the later profiles.

```sh
python3 -B scripts/cloud_prefix.py --at-least "$RUN41" 33 "$HERE/history"
python3 -B scripts/cloud_prefix.py --extend "$RUN41" 44 "$OUT-history"
cmp "$OUT-history/prefix.sha256" "$HERE/through44.sha256"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/cloud_shell.jl "$RUN41" "$HERE/history/prefix.sha256" "$OUT" 1 33 84
python3 -B scripts/cloud_chemistry.py "$RUN41" 1 33 --zone 83 > "$OUT/donor.csv"
python3 -B scripts/cloud_chemistry.py "$RUN41" 34 44 --zone 83 | cmp - "$HERE/donor44.csv"
python3 -B scripts/cloud_chemistry.py "$RUN41" 34 44 --zone 84 | cmp - "$HERE/receiver44.csv"
python3 -B test/check_cloud_shell.py "$RUN41" "$OUT" 1 33 84 > "$OUT/check.csv"
python3 -B test/test_cloud_travel.py
python3 -B scripts/cloud_parcel_pressure.py "$OUT" 83 | cmp - "$HERE/pressure-budget.csv"
python3 -B scripts/cloud_parcel_pressure.py "$HERE/../../.." 83 | cmp - "$HERE/../../../pressure-budget.csv"
python3 -B scripts/cloud_travel.py "$OUT" 83 | cmp - "$HERE/travel.csv"
python3 -B scripts/cloud_travel.py "$HERE/../../.." 83 | cmp - "$HERE/../../../travel.csv"
for n in 0 1 10 19; do
  ck=$(printf 'ck/ck_%09d.h5' "$n")
  python3 -B scripts/compare_cloud_states.py "$RUN36/$ck" "$RUN41/$ck" > "$OUT/shared${n#0}.csv"
done
```
