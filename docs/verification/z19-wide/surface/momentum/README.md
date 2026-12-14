# Coupled infrared momentum trial

**Retain both calculations as diagnostics.** The revised force changes
the direction of the gas velocity at two inner faces. The new angular
and moment energies disagree near the optical depth transition. The
trial does not establish the time of formation or the mass of a star.
The [shared energy flux trial](../projection/README.md) tests a
correction on these same four intervals.

## Independent intervals

Run 56 used `6bb989bc`. The trial uses `f11b6ccc` on
`science-ir-momentum`. See the solver's
`docs/verification/ir-momentum/README.md` for the grey sphere and
moving material tests. The change activates Titan's existing comoving
first moment equation for opaque IR faces while retaining the
time-dependent angular calculation for the Eddington factors. It uses
the same depth weighting as the other groups. No initial profiles,
opacities, rate coefficients or solver tolerances changed.

Each comparison starts from the previous archived state. All
[trial endpoints](resolution.csv) reach the same two-part clock
as the [controls](../replays.csv). There is no transfer of a trial
state to the next interval or to Run 56. An instantaneous change of
the equation on an evolved state can itself excite a transient.

| End step | Centre T change (K) | Max relative density change | Max absolute change in molecular H fraction | Accepted steps |
|---:|---:|---:|---:|---:|
| 229 | +5.71 | 0.278% | 0.000454 | 1 |
| 240 | +24.90 | 1.30% | 0.0194 | 1 |
| 244 | +77.19 | 1.96% | 0.00833 | 2 |
| 251 | −37.32 | 1.69% | 0.00273 | 1 |

The [substeps](substeps.csv) include one error-test rejection at
244. Accepted durations there are 2095.00 and 906.19 s. The
[momentum file](momentum.csv) records face 13 of every accepted
step. [Full stage profiles](faces.csv) cover both quadrature points
on the 99 interior faces for the other three intervals. They use
the saved TR state after checking the exact trial clock and angular
history. The lab column is the power from the angular sweep per area,
and transported is the lab flux in the energy equation. The residual
column is the assembled flux row times c/A. Its meaning changes with
the weight of the first moment equation.

At 240, face 13 starts at −545.40 m/s. The control ends at +48.99 m/s
and the trial ends at −638.28 m/s. Total outward radiation acceleration
falls from 20.042 to 1.55e−7 cm/s². The trial IR contribution is
1.42838e−9 cm/s². Its pressure gradient gives 1.42858e−9 cm/s²
and its temporal term subtracts 1.93442e−13 cm/s². At 244, face 1
ends at +81.33 m/s in the control and −0.60 m/s in the trial.
At 251 the control loses the protostar flag. The trial retains it.
The [storage file](storage.csv) includes initial and final velocities
in cm/s and both mass diagnostics in solar masses.

The signed total energy imbalance over 240 is −1.44e38 erg in the
control and −1.30e38 erg in the trial. The latter is 1.26% of
the magnitude of the outward boundary term. The H₂ escape energies
differ by only 3.30e29 erg. The ledger error is too large to infer
a small physical change in the integrated emission. The first trial
cost includes compilation. Warm steps cost 15–18 seconds without
retries on this machine. Allocation totals are cumulative bytes.

## Why the trial is insufficient

The largest relative storage difference in every trial is in shell
30. It rises from 0.435% at 229 to 0.493% at 251. The controls reach
only 2.40e−7 as a fraction of local energy. The ratio of the volume
integral of the absolute difference to the total IR energy is about
1.3e−14 in both calculations. Exterior radiation dominates the
integral, so this global measure can miss an important local error.

At each stage let D be the moment energy density minus the angular
mean and h the stage length times its implicit weight in seconds.
For extinction χ per cm, divide the shell energy difference equation
by L = 1/h + cχ. Then D is the sum of

* carry, the old D divided by hL, using extrapolated history for BDF2
* leakage, the outer minus inner difference of angular minus transported
  luminosity, divided by shell volume and L
* equation, the residual of the moment energy equation divided by volume and L.

At 240 in shell 30 the BDF endpoint D is −5.21931e−4 erg/cm³.
The respective contributions are −2.74172e−5, −4.94514e−4 and
−2.88e−17 erg/cm³. The face depth used for blending is 0.492.
The [check](../../../../../test/check_ir_trial.py) verifies the
decomposition in all 594 samples to the roundoff scale of angular
summation. This is a discrepancy between the discretizations.
Tightening Newton tolerances cannot equate their transported powers.
A replacement needs one conserved energy with consistent angular
evolution. It must separately demonstrate the correct force and flux,
including at intermediate depths, before a continuous run.

## Regression status

The trial passed smoke, workflow and solver tests (12,316 solver checks)
and a fresh two-step CLI run. Production passed 396 of 399 checks.
The three failed derivative comparisons in `test/test_production_gates.jl`
at lines 442, 472 and 532 also fail on the original solver. The
[numerical diagnostics](d1.txt) match byte for byte on both commits
after removing elapsed seconds from the first 27 log lines with
`head -27 "$log" | sed -E 's/ +\([0-9.]+ s\)$//'`. No tolerance was
relaxed. These failures remain open.

## Reproduce

Use the [Run 56 data and prefix](../README.md#repeat). Set TRIAL
to a separate checkout of the trial commit with the Run 56 Julia
environment. Run from this verification tree, with one thread for
Julia and numerical libraries. Keep both output directories new.

```sh
p="$check/through-255/prefix.sha256"
b=docs/verification/z19-wide/surface/momentum
tmp=$(mktemp -d)
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$TRIAL" \
  scripts/cloud_ir_trial.jl "$TABLES" "$RUN" "$p" "$tmp/replay" 240 229 244 251
cmp "$tmp/replay/trial.toml" "$b/trial.toml"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$TRIAL" \
  scripts/cloud_ir_compare.jl "$TABLES" "$RUN" "$p" "$tmp/replay" "$tmp/compare" 229 240 244 251
for f in faces storage
do
  cmp "$tmp/compare/$f.csv" "$b/$f.csv"
done
for f in resolution momentum
do
  awk 'FNR==1 && NR>1 {next} {print}' "$tmp/replay"/{229,240,244,251}/"$f.csv" | cmp - "$b/$f.csv"
done
python3 -B test/check_ir_trial.py "$b"
```
