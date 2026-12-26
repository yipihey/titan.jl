# Extending refinement through the line-emitting gas

The [transfer study](../../graded-transfer/grid/README.md) places the
largest local differences at shells 52–53 in Run 106, step 384.
The inner 60 shells cover more than 90% of the absolute line power
at 10¹²–10¹⁵ hydrogen nuclei/cm³. The 161-shell trial bisects the
central sphere in radius and shells 2–60 in log radius. All parents
retain their original faces, including the origin and outer boundary.
This coverage does not extend to the diffuse early cloud.

## The requested pressure-fit mass is a threshold

The [initialization check](initial.csv) regenerates the full step-zero
states of Runs 106 and 107 exactly before comparing new grids.
All six cases contain 20,000 solar masses with the same boundary
velocity of −2.94748 km/s and the same static halo. The fitted pressure
drop across each dual shell is a fraction of the gravitational weight.
The maximum discrepancy relative to local pressure is below 9e−16.

| Shells | Requested M☉ | Actual M☉ | Fit radius (cm) | Support fraction |
|---:|---:|---:|---:|---:|
| 101 | 72.48 | 126.80 | 3.318e18 | 0.73423 |
| 137 | 72.48 | 126.80 | 3.318e18 | 0.73423 |
| 161 | 72.48 | 126.80 | 3.318e18 | 0.73423 |
| 167 | 72.48 | 126.80 | 3.318e18 | 0.73423 |
| 202 | 72.48 | 94.69 | 2.916e18 | 0.77774 |
| 202 | 126.80 | 126.80 | 3.318e18 | 0.76957 |

The fit uses the first enclosing face and pressure in the next shell.
Even when the doubled grid uses the original enclosing mass as its
threshold, the discrete overburden and exterior pressure sample change.
The largest initial velocity difference at a shared face is then
69.48 cm/s, compared with 140.90 cm/s at the original threshold.
The 161-shell trial limits this difference to 2.37e−10 cm/s and
the mass difference to 1.28e−13 solar masses. The fit changes the
initial gas distribution. No additional force acts during evolution.

## Startup pilot

The [comparison](startup.csv) covers initialization and 25 accepted
steps on the 101- and 161-shell grids. Both clock components agree
through 1.01000673176e11 s. Subtract each run's initial velocity at
each shared face before differencing the changes. The maximum is
7.91e−7 cm/s at the outer face of original shell 59 at step 25.
The central temperature difference within the original sphere is
5.00e−9 K at that time. Velocities are in cm/s, masses in g, line
powers in erg/s. T and xH₂ use gas mass and H nuclei weighting.

The two L1 columns divide the sum of absolute differences in shell
power by the sum of absolute original shell powers, over all shells
or just the first 60. They use saved Float32 line divergences and
Float64 volumes. Nearly equal whole-cloud results reflect identical
rounded values in the dominant exterior shells. They cannot establish
that the underlying luminosities agree to machine precision. The
pilot stops before the emitting region reaches the refined grid.

## Reproduce

Use solver c345dfc6 as SRCJ and original Runs 106 and 107 as F and J.
Set TABLES to the verified v1 data directory. Use new paths for INIT
and PILOT. Run the analysis commands from the audit checkout.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --project="$SRCJ" --startup-file=no --compiled-modules=existing \
  scripts/graded_envelope.jl "$TABLES" "$F" "$J" "$INIT"
(cd "$SRCJ" && python3 -B bin/titan run z19 --cloud-msun 20000 \
  --nz 161 --core-cells 2 --bisect-log 59 --inner-rsun 0.02316917068133499 \
  --rtol 0.0003125 --compatible-gravity-work --cia --matched-ir \
  --support-msun 72.48364088190752 --h2-iteration secant --precond-lw \
  --correct-thermal-groups --existing-cache --h2-tables "$TABLES" --out "$PILOT" \
  --every 1 --snap 1 --steps 25 --wall 1200 --until 3.15576e14 \
  --h2-spectrum racppk --reconstruct-ir --compensated-density \
  --compensated-exchange --compensated-atomic-lines)
python3 -B scripts/graded_envelope.py "$F" "$PILOT" 25 > "$INIT/startup.csv"
```
