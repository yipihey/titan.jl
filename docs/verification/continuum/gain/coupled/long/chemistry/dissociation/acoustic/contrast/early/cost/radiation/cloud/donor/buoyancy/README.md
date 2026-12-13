# Radiation pressure in the buoyancy gradient

At the [numerical stop](../stop/) the equilibrium radiation pressure
in shell 1 exceeds the evolved radial radiation pressure by a factor
of 3.67e7. Substituting the evolved pressure at fixed state increases
the inward convective flux by 2.80%. At the earlier flow reversal
the same substitution increases its magnitude by over five orders of
magnitude. Neither result predicts the heat flux after the gas and
turbulent speed respond.

The [heat exchange test](../pair/) isolates the effect of this
pressure change on local feedback with a control at the parent
revision.

## Experiment

Titan v1 at 6e912d8 uses gas pressure plus fE in `_tdc!` in
`julia/TitanResidFast.jl`. Its parcel derivatives separately include
equilibrium radiation in `julia/LResp.jl`. In Run 32 at 2596df8 the
buoyancy gradient itself uses the equilibrium field. Trial
`6e05d49cb99bb420d55c4a19fc302a694d8b6184` on science-cloud-buoyancy
recovers the v1 distinction. For each zone it adds the radial stress
Σ f_g E_g to the stage gas pressure. It uses that sum in the
background pressure gradient and face pressure scale height. Group
energies and gas pressure use the same time weights as the momentum
equation. The stress uses the current closure per group. Nonpositive
trial pressures invalidate the logarithmic gradient.

The parcel derivatives, turnover frequency, eddy opacity and length
prescription remain as in the [parent solver](../../combined/core/).
In particular the parcel heat capacity still includes equilibrium
radiation. Its applicability in transparent gas is unresolved. The
trial does not reproduce all of v1. It also inherits separate changes
to transport since Run 32. Use Run 34 for a future 100-shell coupled
comparison with the same initial conditions.

## First interior face

The [36 samples](pressure.csv) include six faces per snapshot.
Pressure units are dyn/cm² and fluxes are erg cm⁻² s⁻¹ with positive
outward. Columns eq_lo and rad_lo give just the radiation terms in
the inner neighbour. Each calculation adds gas_lo. The fluxes below
use the same zone opacity and turbulent speed. The other opacity
columns retain the [earlier fixed-state definitions](../../../../../../../).

| Step | Equilibrium pressure | Evolved stress | Original flux | Trial flux |
|---:|---:|---:|---:|---:|
| 20 | 2.356e−6 | 2.225e−8 | +2.59e−34 | −1.60e−32 |
| 222 | 2.152e−6 | 1.037e−6 | +1.12e−14 | −4.24e−14 |
| 272 | 0.03756 | 2.817e−6 | −2.86e−4 | −1.98 |
| 289 | 0.2233 | 2.923e−7 | −3.68e−5 | −15.37 |
| 304 | 0.7522 | 1.655e−7 | −0.974 | −90.41 |
| 345 | 29.61 | 8.073e−7 | −624,416 | −641,929 |

The original operator reproduces the archived Explorer heating.
The trial reproduces the field-pressure predictions of the original
analysis byte for byte. A separate residual check paired each
checkpoint with its predecessor at weight ½ and verified all 100
ambient pressures against independently summed group stresses. These
pairs exercise the interpolation code. They are not saved intermediate
stages or new accepted steps. All 666 replay assertions passed.

The trial also passed the smoke tests and a 12-shell Eulerian check
through step 2 at 5.0e6 s. For the independent cloud experiment,
first run the workflow, solver, production, gravity, H₂, unit and
integration tests in the clean trial checkout. Use the same
[100-shell cloud command](../../) and tables as Run 34 with a
fresh output directory. Verify the initial checkpoint with h5diff
and compare the configurations, boundaries and Julia manifests before
attributing differences to the new background gradient.

In the Explorer choose **Equilibrium / evolved radiation** and probe
`lte_pressure_ratio` or `radial_stress`. At all 36 samples the maximum
relative discrepancy against the full-precision replay was 1.40e−6
or less on both phone and desktop. The test bounds the propagated
Float32 errors in log T, log E and f. CSV exports retain the derived
values. The panel compares two pressures independently of the
discretization used by the selected run.

## Reproduce

Use the [cloud environment](../../), a clean donor checkout as DONOR,
the trial checkout as TRIAL and the original Run 32 directory as RUN.
Set HERE to this directory, OUT to a new directory and URL to the
Explorer with Run 32 selected. Run these commands from the analysis
checkout. The checks read checkpoints without writing to RUN.

```sh
set -e
mkdir "$OUT"
python3 -B scripts/cloud_prefix.py --at-least "$RUN" 345 "$HERE/.."
julia --compiled-modules=existing -O0 -t1 --startup-file=no --project="$DONOR" -e '
include("scripts/cloud_pressure.jl")
for n in (20,222,272,289,304,345)
    pressure_history(ARGS[1],joinpath(ARGS[2],"base-$n"),n,n,6)
end' "$RUN" "$OUT"
julia --compiled-modules=existing -O0 -t1 --startup-file=no --project="$TRIAL" \
  "$TRIAL/test/check_buoyancy.jl" "$RUN" "$HERE/../prefix.sha256" "$OUT" 20 222 272 289 304 345
head -1 "$OUT/base-20/pressure.csv" > "$OUT/pressure.csv"
for n in 20 222 272 289 304 345
do
  cmp "$OUT/base-$n/pressure.csv" "$OUT/trial-$n/pressure.csv"
  tail -n +2 "$OUT/base-$n/pressure.csv" >> "$OUT/pressure.csv"
done
cmp "$HERE/pressure.csv" "$OUT/pressure.csv"
node test/explorer_stress.cjs "$URL" "$OUT/pressure.csv"
```
