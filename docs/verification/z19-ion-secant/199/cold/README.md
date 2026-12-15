# Run 65 fails the dilute convection check

The [199-shell experiment](../README.md) reproduces the mechanism
seen in [Run 58](../../../z19-density/nested199/pulse/enthalpy/cold/README.md).
Shell 138 loses energy to a hotter shell. Treat the later trajectory
as diagnostic. The new solver, time subdivision and continued H₂
coupling have not removed this behavior. No solver coefficients,
physics or initial data changed during the replay.
The [parcel pressure test](pressure/README.md) identifies the
hotter neighbour as the dominant contribution to the face heat
capacity and tests the LTE assumption against the evolved stress.
The [later decline](decline/README.md) separates the effect of each
temperature on the face power and traces the retry at 98. The
[two-grid replay](decline/shared/README.md) compares those shells
with their parent at two exact clocks.

## Crossing the 54.5 K radiation bath

Step 83 begins with shell 138 at 58.4823 K. Each refinement starts
at checkpoint 82 and reaches the same two-part time after
902,556,447.47 s. The unrefined solution reproduces the complete
original checkpoint. These are independent replays, excluded from
the live history.

| Steps | Final T₁₃₈ (K) | Heat from convection in 138 (erg) | Through outer face (erg) | H₂ loss in 138 (erg) | All GMRES |
|---:|---:|---:|---:|---:|---:|
| 1 | 51.61022 | −3.40792 × 10³⁹ | +3.45654 × 10³⁹ | 8.805 × 10³¹ | 71 |
| 2 | 51.61507 | −3.40558 × 10³⁹ | +3.45417 × 10³⁹ | 8.872 × 10³¹ | 49 |
| 4 | 51.61629 | −3.40499 × 10³⁹ | +3.45357 × 10³⁹ | 8.889 × 10³¹ | 83 |

The [two faces](faces.csv) are outward positive. The outer face
carries heat from colder to hotter gas at **all 14 stage samples**
across these three replays. At the original endpoint the inferred
enthalpy contrast F/w is 80,691 times the mean gas thermal scale
ρ k T / m_H [across the face](stages.csv). This diagnostic tests
the magnitude of the closure without assuming that every temperature
inversion indicates an instability.

The [local energy comparison](exchange.csv) separates convection
from the held line loss in the two accepted stages, reconstructed
from the thermal equations. H₂ cools on balance over the interval.
In the four-step replay it heats shell 138 during the final two
substeps. A snapshot at the endpoint would give the wrong sign
for the integrated line loss. The convection sink is 38 million
times larger than that integrated loss. The result cannot be
explained by the H₂ sign change.

The change in endpoint temperature decreases from 0.00484 to
0.00122 K on successive refinement. Even four steps leave the
temperature below the radiation bath. A bath supplies no automatic
temperature floor. The [global energy imbalance](resolution.csv)
increases with refinement. The [cost](cost.csv) includes compilation
in the first step, and [line closure](line-closure.csv) checks each
accepted stage. These results constrain time sensitivity over one
interval only. Shell resolution and the physical adequacy of the
convection closure remain open.

## Explorer and reproduction

Choose Run 65, Convection, step 83. Tap **Inspect coldest zone**
in Gas heating by process to select the same zone in the heat
replay. The [phone test](mobile.json) compares the five coldest-shell
histories with the independently read binary export. The [table
test](table.log) checks all 597 rows of downloaded heat data at
375 and 1280 pixels. A live run may have additional frames.

Use [the parent environment](../README.md), the unmodified solver S
at `7dafa1ed`, the original FINE directory and a new OUT.

```bash
set -eo pipefail
p=docs/verification/z19-ion-secant/199/cold
d="$OUT/fine83"
o="$OUT/cold83"
python3 -B scripts/cloud_prefix.py "$FINE" 83 "$d" --extend
cat "$p/../prefix.sha256" "$p/../34/extension.sha256" "$p/../pulse/extension.sha256" "$p/extension.sha256" | cmp - "$d/prefix.sha256"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S" -e '
include("scripts/cloud_refined_balance.jl")
lit,root,pin,out=ARGS
verify_cloud_inputs(root,pin,82,83)
mkdir(out)
refine_cloud_step(replay_tables(lit,root),root,joinpath(out,"83"),83,[1,2,4];
    shells=true,momentum_face=138,save_substeps=true,radiation=true,stage_records=true)
verify_cloud_inputs(root,pin,82,83)
refined_balance(lit,root,pin,"-",out,joinpath(out,"balance"),[83];levels=(1,2,4))
' "$TABLES" "$FINE" "$d/prefix.sha256" "$o"
h5diff -q "$FINE/ck/ck_000000083.h5" "$o/83/bins-1.h5"
python3 -B scripts/refinement_cost.py "$FINE" "$o/83"
python3 -B scripts/refinement_face.py "$FINE" "$o/83" 138 | cmp - "$p/stages.csv"
python3 -B test/check_refined_face.py "$FINE" "$o/83" "$o/balance" 138 "$o/exchange.csv"
cmp "$p/exchange.csv" "$o/exchange.csv"
python3 -B scripts/refinement_faces.py "$FINE" "$o/83" > "$o/faces.csv"
awk -F, 'NR==1||$3==138||$3==139' "$o/faces.csv" | cmp - "$p/faces.csv"
```

Include `(FINE, d/"prefix.sha256", o/"83")` as a heat replay
in the read-only explorer server, with those variables as paths.
Use the assigned run ID when serving a different catalog.

```bash
node test/explorer_cold.cjs "${PUBLIC}?run=run65&view=convection&step=83&zone=138" "$FINE"
node test/explorer_heat.cjs "${PUBLIC}?run=run65&view=convection" "$o/faces.csv"
```
