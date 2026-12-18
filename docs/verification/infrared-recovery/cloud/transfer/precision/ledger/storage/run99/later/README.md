# Run 99 through step 1185

[History](history.csv) · [Cost and imbalance](cost.csv) ·
[Surface motion](surface.csv) · [Core support](support.csv) ·
[Forces outside shell 16](balance.csv) · [LW estimates](lw.csv) ·
[54 more checkpoints and updated history](through1185.tar.xz)

This continues the [same experiment](../README.md) on the unmodified
controller. In the 126 accepted steps from the numerical branch at
1059, 342,984 s elapsed, or 3.97 days. The central temperature reached
58,728 K, density 0.1150 g cm⁻³ and the fraction of H nuclei in H₂
0.03236. The candidate surface encloses 0.005808 solar masses.
It stayed at 1.44638 solar radii throughout the latest 54 intervals.
Nuclear luminosity remains zero.

## Where is pressure balanced?

In the additional 54 states, the gas, turbulent and radiation support
divided by gravity at the first interior face ranges from 0.999769 to
1.000143. The first shell stays within 0.082% of the second in temperature
and 0.53% in density. No saved gravitational acceleration differs from the
independent reconstruction at the precision of the explorer fields.

The outer face of shell 16 shows a different balance. At step 1132,
in units of the inward gravitational acceleration magnitude, the pressure
term is +1.560, artificial viscosity −0.494 and advection −0.039.
Radiation contributes less than one part in a million here.
The net outward acceleration is +0.0268. At 1185 the corresponding
viscosity term is −0.133 and net acceleration +0.00168. This comparison
uses the same face even as the Mach-selected core changes. The size of
the artificial viscosity term near the accretion shock warrants a spatial
refinement test before interpreting that layer as hydrostatic.

The [viscosity replay and spherical shock benchmark](../shock/README.md)
locate the dissipation and separate timestep errors from mesh errors.

## Do the previous stopping predictions generalize?

Across the [next 54 proposals](events.csv), both predictors from
[step 1104](../convection/README.md) select only the outer face of
shell 11 at step 1160. Its [speed](face.csv) fell from 97.05 cm s⁻¹
to zero. The linear estimate is 151.45 s and the quadratic estimate
149.57 s. The original 1,642.69 s step was accepted without a retry.
A predictor applied unconditionally here would have shortened the
proposal by a factor of eleven. This screen checks the next saved
state only. It cannot measure the heat error or the later cost of
making the split. Keep the controller unchanged.

## What caused the two additional retries?

The first proposal and its retry were replayed from the preceding
checkpoint in each case. The complete accepted state matches in HDF5.
The table reports the maximum normalized error in each named family
on the initial attempt, with acceptance limit 1.2.

| Step | Peak quantity | Initial | Accepted | Initial IR | Initial LW |
| --- | --- | ---: | ---: | ---: | ---: |
| [1136](1136.csv) | H₂ fraction, shell 18 | 1.2193 | 0.5496 | 6.68e−4 | 3.75e−7 |
| [1185](1185.csv) | Radial velocity, face 21 | 1.4830 | 0.8344 | 2.85e−4 | 1.13e−6 |

Face 21 is outside shell 20, counting the origin as face 1. On the
longer proposal its infall speed decreased from 22.640 through 22.508
to 22.447 km s⁻¹. In the earlier retry the H₂ fraction in hydrogen
nuclei fell from 0.08032 through 0.07335 to 0.06878 on the longer
proposal. Curvature, including all coupled effects, sets the estimator.
The H₂ change cannot be attributed to one reaction from this trace.

All four rejections since step 1059 were timestep errors. None was
a Newton failure or a radiation midpoint rejection. Across 126 steps
the solver used 6,726 GMRES iterations with 656 H₂ transfers and 124
reuses. Summed step time was 3,481 s including compilation. The sum of
absolute step energy errors was 3.93 × 10³⁶ erg, or 5.81 × 10⁻⁶ of
the integrated H₂ escape. The sum of absolute continuum residuals
before cancellation was 6.22 × 10³⁸ erg. The global energy check alone
cannot bound individual radiation errors.

## Reproduction

From the verification checkout in Bash with Python 3.12 and the HDF5
tools, rebuild the branch by applying its two extensions in order.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/transfer/precision/ledger
b="$d/retry/span"
a="$d/storage/run99"
r="$a/later"
w=$(mktemp -d)
for dir in "$b" "$b/branch" "$a" "$r"; do (cd "$dir" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$b/measurements.tar.xz" -C "$w" cloud
tar -xJf "$b/branch/branch.tar.xz" -C "$w" branch
mv "$w/branch" "$w/live"
tar -xJf "$a/extension.tar.xz" -C "$w"
tar -xJf "$r/through1185.tar.xz" -C "$w"
python3 -B test/check_precision_branch.py "$w/cloud" "$w/live" "$w/report" 1185
python3 -B test/check_surface_history.py --slice "$w/live" "$w/faces" 1059 1185
python3 -B - "$w/live" "$w/report" <<'PY'
from pathlib import Path
from check_precision_convection import screen
from compare_projection_window import save
from force_window import saved_frames
import sys
root,out=map(Path,sys.argv[1:])
save(out/"events.csv",screen(root,1132,1185))
save(out/"face.csv",(dict(step=k,zone=11,speed=f["parcel_speed"][10],
                         buoyancy=f["parcel_buoyancy"][10],flux=f["parcel_flux"][10])
                    for k,_,f in saved_frames(root,1157,1162)))
def balance():
    j=15  # index in the outer-face arrays, just outside shell 16
    for k,_,f in saved_frames(root,1132,1185):
        g=abs(f["mom_gravity"][j])
        yield dict(step=k,zone=j+1,g_cm_s2=g,
                   **{name:f["mom_"+name][j]/g for name in
                      ("gravity","pressure","radiation","viscosity","advection","net")})
save(out/"balance.csv",balance())
PY
for file in "$w/report/"* "$w/faces/"*; do cmp "$file" "$r/${file##*/}"; done
for step in 1136 1185; do
    python3 -B test/check_precision_retry.py "$w/live" "$r/$step.csv"
done
```

The [earlier experiments](../convection/README.md#reproduction) specify
the solver checkout, tables and single-thread environment. With the
same jl array and the extracted checkpoints above, replay each retry
in a fresh process. The mobile test uses the Run 99 explorer base URL.

```bash
for step in 1136 1185; do
    "${jl[@]}" test/precision_retry.jl "$LIT" "$w/live" "$w/$step" "$step"
    cmp "$w/$step/peaks.csv" "$r/$step.csv"
    h5diff -q "$w/$step/trial-$step.h5" "$w/live/ck/ck_00000$step.h5"
done
node --single-threaded test/explorer_surface_branch.cjs "$URL" "$r/surface.csv" 1185
```
