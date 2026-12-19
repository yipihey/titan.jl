# Coupled red cloud with the radiation momentum row

This control asks how the [transparent pulse result](../pulse.md)
affects a coupled calculation. Start with the entire step zero state
of Run 49. Keep the velocity field, central sphere, halo, all six
radiation groups, line transfer, continuum, chemistry, convection
and time controller. Reinitialize the H₂ solution and require an
exact match to every state field before stepping.

The only configuration change is radiation.flux_tie_hi from 1 to 0.
In this version flux_tie_weight returns zero for this option. All
interior faces then use the existing time-dependent momentum row
instead of interpolating toward the angular flux constraint. The
same weight controls interpolation of radiation pressure work.
The Eddington factors still come from the stationary angular solver.
This is a sensitivity experiment. The pulse test shows limitations
of both formulations. Neither the early acoustic signal nor the
late central radiation anomaly should be judged by stability alone.

Use the [Run 49 archive and H₂ inputs](README.md#reproduction) with
Julia 1.12.6 and the original optimization and thread settings.
Verify the archived solver before loading it. Choose a new output
directory for each experiment. This command records every step,
checks the runtime against the archive, and uses the original
5,429.56 yr comparison target and step and wall budgets. The
diagnostic writer creates its own output directory and saves the
driver, parent hashes and control settings beside the solver products.
No experiment is appended to Run 49.

```sh
set -eu
export JULIA_NUM_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=docs/verification/red/density/settling/rays
out=$(mktemp -d)
python3 -B - "$FIT" "$p/fit/prefix.sha256" <<'PY'
from pathlib import Path
import json,sys
from scripts.cloud_prefix import pinned_provenance,file_digest
root,manifest = map(Path,sys.argv[1:])
pinned_provenance(root,manifest,[0])
files=json.loads((root/'provenance.json').read_text())['files']
for name,sha in files.items():
    if file_digest(root/'source'/name)!=sha:
        raise SystemExit('source mismatch '+name)
print('verified',len(files),'archived solver inputs')
PY
julia --startup-file=no --compiled-modules=existing -t1 -O2 \
    --project="$FIT/source" scripts/cloud_momentum_control.jl \
    "$TABLES" "$FIT" "$p/fit/prefix.sha256" "$out/red-momentum"
```

## Validate the comparison

The initial Julia state, including all line populations and controller
fields, matches exactly after initialization. The boundary files
match byte for byte. The independent HDF5 comparison reports zero
differences in all 48 rows (including aggregate and individual group
fields). The initial outer radius of the first shell is 2.0871e9 cm.
The left edge remains at zero.

The force comparison also checks the initial states, shared faces,
frame payloads and both parts of the clock. The momentum option
requires a positive reference threshold and a zero trial threshold.
No other configuration change is permitted. Use the actual step
numbers at matched physical times when comparing later outputs.

```sh
control="$out/red-momentum"
cmp "$FIT/boundary.toml" "$control/boundary.toml"
python3 -B scripts/compare_cloud_states.py --momentum \
  "$FIT/ck/ck_000000000.h5" "$control/ck/ck_000000000.h5" > "$out/initial.csv"
python3 -B scripts/compare_cloud_forces.py --momentum \
  "$FIT" 0 "$control" 0 > "$out/initial-forces.csv"
python3 -B scripts/compare_cloud_forces.py --momentum --powers \
  "$FIT" 0 "$control" 0 > "$out/initial-powers.csv"
```

## Common endpoint at 5,429.56 yr

Run 52 reached the requested clock, 171343864040.43484 s with
zero low component. All 28 saved clocks including the initial state
match [Run 49](fit/solver.csv). The [comparison](momentum/matched.csv)
uses the two parts of each timestamp. Compare [final fields](momentum/state-27.csv)
and the [velocity peak](momentum/speed.csv).

| Observable at step 27 | Run 49 | Run 52 |
|---|---:|---:|
| Radius of peak outward speed (pc) | 0.00288549 | 0.00288549 |
| Peak outward face speed (m/s) | 11.940197 | 11.940191 |
| Maximum outward shell Mach number inside plateau | 0.00700558 | 0.00700557 |
| Central temperature (K) | 257.02838 | 257.02575 |
| Central minus second shell temperature (K) | +1.04e−9 | −6.95e−4 |
| Fraction of central deuterium in HD | 0.00514966 | 0.00521721 |
| Escaped H₂ line energy (erg) | 4.36133959e44 | 4.36133971e44 |
| Cumulative signed energy imbalance (erg) | −2.55e39 | −4.32e39 |

The peak first appears in both records at step 26 on face 123
and moves to face 121. Two positive samples give only a crude
pattern speed of −1.30 km/s. The [finer sampling and grid comparison](../../space/wave/README.md)
better constrain the acoustic interpretation. The small pulse survives
the change in radiation transport. The gas speeds agree much more
closely between these controls than between grids. Central HD changes
by 1.31% relative to Run 49, despite a maximum fractional temperature
change of 1.03e−5 or less. The smaller central temperature in Run 52
needs scrutiny even though the amplitude is still small.

The [solver ledger](momentum/solver.csv) records 27 accepted steps
with no retries, 218 Newton iterations, 495 GMRES iterations and 81
H₂ transfers plus one at initialization. The steps took 796 s in total,
including 309 s for step one with compilation. This excludes startup
and output between steps. The [worker](momentum/status.toml) peaked
at 6.29 GB RSS. The final step allocated 255 MB cumulatively. This
does not measure retained state. The whole output directory used
about 8 MiB. The 28 frames and 2,979,200 profile bytes served by the
phone viewer matched the original ledgers and binary data. Its
direct Julia output label lacks managed source metadata. The control
has a [separate input record](momentum/prefix.sha256).

### Repeat the analysis

The matched table records maximum face velocity in km/s, energies
in erg and group 1 shell 2 energy density (ir2) in erg/cm³. Masses
are in solar units. Use the original run for byte comparisons since
the recorded times, process data and file digests can change on rerun.
Use a fresh directory and --extend for newly generated records.

```sh
python3 -B scripts/red_momentum.py "$FIT" 27 "$control" 27 "$p/momentum"
python3 -B scripts/red_wave_speed.py "$control" 27 | cmp - "$p/momentum/speed.csv"
python3 -B scripts/compare_cloud_states.py --momentum \
  "$FIT/ck/ck_000000027.h5" "$control/ck/ck_000000027.h5" | cmp - "$p/momentum/state-27.csv"
```

## Resolve the small infrared signal above the background

Use [the same independent angular calculation](README.md) separately
through each saved medium. At the common endpoint in shell 2, write
B for the incident group 1 background energy density and report
(E − B)/B.

| Calculation | Run 49 | Run 52 |
|---|---:|---:|
| Evolved excess | 3.80855e−3 | 6.52836e−10 |
| Angular replay excess | 2.31459e−7 | 2.31461e−7 |
| Evolved excess divided by replay excess | 16,455 | 0.0028205 |

Dividing the **total** energies gives 1.0038083 and 0.99999977,
which hides much of the discrepancy. In the [Run 52 replay](momentum/ir.csv)
the HD contribution accounts for nearly all the excess. The
[combined radial and temporal refinement](momentum/ir-audit.csv)
changes the final excess by 2.12e−12 B rounded up. The two replay
excesses differ by 2.72e−12 B. This small difference is comparable
to the refinement sensitivity. The two evolved fields lie on
opposite sides of the replay estimates. Keeping the momentum row
alone does not recover the small excess in this test.

These are prescribed media with shared source coefficients, frozen
gas feedback and no velocity terms in the angular comparison. The
refinement test cannot bound the effect of those omissions on a small
excess. The result motivates testing the radiation energy and flux
equations together. It provides no reason to smooth the acoustic
signal, replace the radiation field by hand or change a production
default.

```sh
julia --startup-file=no --compiled-modules=existing -t1 --project="$SOLVER" -O0 \
  scripts/cloud_ir_medium.jl "$TABLES" "$control" "$p/momentum/prefix.sha256" "$out/medium" 27
julia --startup-file=no --compiled-modules=existing -t1 --project="$SOLVER" -O2 \
  scripts/cloud_ir_history.jl "$out/medium/medium.csv" "$out/replay"
cmp "$out/replay/base.csv" "$p/momentum/ir.csv"
python3 -B scripts/cloud_ir_audit.py "$out/replay" "$p/momentum" | cmp - "$p/momentum/ir-audit.csv"
```
