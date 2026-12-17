# Infrared recovery at the Run 96 timestep drop

The [later cycle test](cycle/README.md) follows 57 repetitions of
the six-step pattern and compares reconstructed histories at the
same physical time.

[Run 98](cloud/README.md) tests both options from the original cloud.
The [stellar benchmark investigation](../stellar-quadrature/README.md)
records separate limits on interpreting a later stellar outcome.

At step 674 a failed Newton solve triggered a change of timestep.
The smaller steps disturbed the angular field and produced four more
rejections. An experimental numerical correction allowed a single
572.385889 s step with all six radiation groups, H₂ transfer, chemistry,
gravity and convection active. Time and spatial resolution still matter
for the flux. None of these experiments extends the physical lineage.

[Source data](trials.tar.xz) · [Work](cost.csv) · [Energy](energy.csv) ·
[Profiles](matched.csv) · [Controller](response.csv) · [Angular terms](rays.csv) ·
[Moment checks](angles.csv) · [Prescribed rays](paths.csv) · [Solver check](native.csv)

## Which change prevents the rejection?

Each case starts at the same unmodified checkpoint 673, with a fresh
line cache and proposal of 572.385889166128 s. All use the original
acceptance limit 1.2. The [earlier experiment](../lw-predictor/control/collapse/history/hot/retry/README.md)
describes the gas check. Recovery includes the two-word IR energy in
the existing optional local correction when that check fails. The
[shape option](../cloud-envelope/transport/reconstruct/README.md)
reconstructs the old intensity inside each ray segment. The original
solver uses one constant intensity per direction and segment.

| First accepted step | Duration (s) | GMRES including retries | H₂ transfers | Time error | Limiting IR shell |
|---|---:|---:|---:|---:|---:|
| Original | 13.016 | 253 | 30 | 0.979 | 31 |
| Recovery | 572.386 | 32 | 6 | 0.308 | 41 |
| Shape | 286.193 | 150 | 8 | 1.054 | 32 |
| Both | 572.386 | 36 | 6 | 0.546 | 31 |

Original reproduces the entire saved state. It uses one extra transfer
relative to the continuous solver's warm cache. Its first attempt
failed before the error estimator ran. The [prior replay](../lw-predictor/control/collapse/history/hot/retry/span/README.md)
records the five subsequent estimates and the negligible LW contribution.
Files named mid and end are trial states saved **before** the clock
commit. Their filename suffix counts completed estimates, excluding
any earlier nonlinear rejection. Only accepted.h5 is a committed step.

## Where the curvature comes from

For each shell the code uses a fixed offset f from the proposed final
total radiation energy. Split each log difference into the energy
difference times the secant slope of log(E + f), with the derivative
at equal endpoints. Apply those slopes to changes in the inward and
outward means with independently integrated volumes. The isotropic CMB
drops out. This resolves the signed curvature before taking its absolute
value and applying the local controller weight. The independent sum is
checked against the scalar result with an allowance from the measured
moment mismatch and rounding. Directional energies are nonnegative and
the largest relative scalar versus angular gap is below 4.34e-12.

At the 91.187 s attempt the shell 32 contributions are +7.486 outward
and −0.669 inward. The outward rays turning in shell 32 alone contribute
+3.947. At 286.193 s the original signed sum is +2.559. Reconstructing
the old intensity changes it to −2.206. Gas temperature in this shell
changes by less than 0.00053 K across any of these attempts. The face
between shells 31 and 32 has radius 3.7467565e12 cm. Their radial
light crossing times are 28.46 and 36.85 s. Its original angular
weight is 0.616. All tables here use face index 1 for the origin,
except raw prescribed-medium rows where k labels the shell's outer face.

## Compare the same physical time

Use the archived continuous solution through step 690. A separate
restart caps its next step at 16.7637582394742 s to reach exactly
the two clock words of the recovery endpoint. There is no interpolation.
The original step 691 remains in the archive as the other side of the
bracket. The shape-only trial is shorter and excluded from this table.

| Case | Steps | GMRES | Transfers | Integrated absolute radiation residual (erg) | Max ΔT (K) | Max ΔxH₂ | Peak-normalized IR flux difference |
|---|---:|---:|---:|---:|---:|---:|---:|
| Control | 18 | 730 | 121 | 1.161e38 | — | — | — |
| Recovery | 1 | 32 | 6 | 4.486e36 | 0.00639 | 2.44e-7 | 3.443% |
| Both | 1 | 36 | 6 | 5.243e36 | 0.00639 | 2.44e-7 | 3.523% |

The largest flux change is at face 32. Divide the maximum absolute
difference by the control's peak over all faces. The control follows
the original short steps and has its own discretization error. Work
counts include rejected attempts. They cannot predict a wall-clock
speedup. This short interval does not establish secular accuracy.

## Independent test of the ray update

Hold the material, scattering source, work, geometry and incident CMB
fixed at 673. Remove the gas response and the moment matching only
for this test. First compute a steady angular distribution by formal
integration. A stationary solution should remain stationary. A single
13.016 s step with constant history perturbs the flux by 16.0% of the
steady peak. With 32 substeps the error grows to 18.1%. The shape
method preserves this particular steady solution to within 2e-16 of
the peak. These errors use faces with nonzero angular weight, including
partially matched faces.

Next take the stored means and integrate the time-dependent equation
along characteristics from the initial profile to each face. Use each
method's own assumed profile. Both have identical segment means. The
stored state cannot tell which subsegment shape is closer to reality.
Independent reference fluxes at 64 and 80 decimal digits round to the
same doubles. Subdivide each directed half chord into p equal lengths,
preserving the initial profile by integrating it over each piece. Keep
the projected annuli, gas shells and material unchanged.

| Duration | Parts per half chord | Steps | Constant endpoint error | Shape endpoint error |
|---|---:|---:|---:|---:|
| 13.016 s | 1 | 1 | 6.02% | 0.290% |
| 13.016 s | 1 | 32 | 8.12% | 0.369% |
| 13.016 s | 16 | 32 | 0.00151% | 0.000232% |
| 572.386 s | 1 | 1 | 0.730% | 0.325% |
| 572.386 s | 1 | 32 | 6.25% | 0.108% |
| 572.386 s | 16 | 32 | 0.470% | 0.0131% |

Each error is the maximum absolute flux error divided by the
corresponding reference peak over the same active faces. The
[full comparison](paths.csv) includes time-averaged flux and the
location of the largest discrepancy. Reducing the timestep alone
can make the constant-history approximation worse. Ray-path
refinement is distinct from refining the gas shells and impact
annuli. These tests motivate a continuous comparison with both
options enabled and independent refinement before using the IR
luminosity for physical conclusions.

## Integrated solver and reproduction

Solver `c65077b53d199de2a43b4af495bbd7a31755e6ea` includes this update
under the existing opt-in `--correct-thermal-groups` policy with transient
IR. The default remains off. Repeating recovery and both through the
compiled solver without method overrides reproduced every field of the
intermediate and final states, including the controller and both clock
words. Each trial accepted four local corrections. Both saved endpoints
reload exactly. The absolute energy imbalance summed over steps was
3.73e35 erg in the control, 1.90e34 erg in recovery and 1.83e34 erg with
both options. Escaped H₂ energy agreed within 2e-11 relative. A restart
from the middle of this collapse is a numerical experiment even when
its inputs and outputs are individually reproducible.

Use Bash, Python 3.11 and the HDF5 command line tools in the verification
checkout. Check the archive and regenerate all tabulations from raw data.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/infrared-recovery
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/trials.tar.xz" -C "$w"
(cd "$w/r96" && shasum -a 256 -c pin/prefix.sha256)
python3 -B test/check_ir_cliff.py "$w/r96" "$w" "$w/initial.h5" "$w/stages"
python3 -B test/check_ir_cliff_control.py "$w" "$w/check"
for f in response rays angles; do cmp "$p/$f.csv" "$w/stages/$f.csv"; done
for f in matched cost energy paths; do cmp "$p/$f.csv" "$w/check/$f.csv"; done
cmp "$p/native.csv" "$w/native/checks.csv"
```

For a fresh replay use Julia 1.12.6 and the same machine and floating
point settings as Run 96. Set X to the instantiated, precompiled solver
at `6607545c565d626c57a2536a90d3b4e5048c1388`, J to the compiled
solver above and LIT to the verified H₂ and CIA table root. Keep the
same shell as above. Use a separate Julia process per trial because
each prototype changes methods in its own process. Physical and solver
records are compared independently of wall times.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
cmd=(julia --startup-file=no --compiled-modules=existing -t1)
d=$(mktemp -d)
cp -R "$w/r96" "$d/r96"
for mode in recovery both original shape; do
    "${cmd[@]}" --project="$X" test/ir_cliff.jl "$LIT" "$d/r96" "$d/$mode" "$mode"
done
"${cmd[@]}" --project="$X" test/ir_cliff_control.jl "$LIT" "$d/r96" "$d"
"${cmd[@]}" --project="$J" test/replay_ir_recovery.jl "$LIT" "$d/r96" "$d" "$d/native"
python3 -B test/check_ir_cliff.py "$d/r96" "$d" "$w/initial.h5" "$d/stages"
python3 -B test/check_ir_cliff_control.py "$d" "$d/check"
for f in response rays angles; do cmp "$p/$f.csv" "$d/stages/$f.csv"; done
for f in matched cost energy paths; do cmp "$p/$f.csv" "$d/check/$f.csv"; done
cmp "$p/native.csv" "$d/native/checks.csv"
```
