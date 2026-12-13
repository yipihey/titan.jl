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
