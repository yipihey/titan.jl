# Run 57 during rapid molecular formation

At step 171, the [centre](central.csv) reaches 1152 K and 9.480e−13 g cm⁻³.
Of its hydrogen nuclei 85.66% are in H₂. The [contiguous half-molecular
region](molecular.csv) now occupies 52 shells and encloses 0.924 M☉
of gas. The threshold selects the same shells in the Float32 profiles
and in the checkpoint doubles. It follows a change of composition.

[Neutral three-body reactions](binding.csv) release binding energy at
116.3 erg g⁻¹ s⁻¹ at the centre. Line cooling there is 134.1 erg g⁻¹ s⁻¹.
The binding contribution already enters through the EOS. These endpoint
rates exclude other terms such as compressional work and cannot be used
alone to predict the temperature change.

## Gravity and mass

The [audit](gravity.csv) covers all 99 interior faces at each of 172
snapshots, including the initial state. Independently integrate the
static halo density and use the checkpoint gas mass at each radius.
The Newtonian acceleration matches every published Float32 value.
Integrating gas density over spherical volumes instead gives a largest
relative gas mass difference of 3.6841e−9 or less. The acceleration
rounds to an adjacent Float32 number on [eight faces](rounding.csv)
across five steps. The acceleration columns are in cm s⁻². This checks
the force for the specified halo and enclosed gas. It does not validate
the physical halo profile or the pressure discretization.

At step 171, the outward pressure moment through shell 55 is 0.678
times the magnitude of the inward gravity moment. The net signed moment
including the other terms is −0.568 in the same units. The weights are
radius times the contributing half-shell masses. These ratios describe
the interior as a whole. The velocity of face 55 is −2.306 km s⁻¹.

## Cost and energy

[Seven steps](solver.csv) advance 125.24 yr in 1228 wall seconds with
205 H₂ transfers and 26,232 GMRES iterations. There are no rejected
steps in this interval. The two [stage powers](h2_stages.csv) reproduce
the [held and escaping energies](conservation.csv) in every step from
1 through 171. For steps 165–171 the [signed totals](lines.csv) give
3.01835e45 erg escaped, 1.33e38 erg held minus escaped, and 2.27e41 erg
total energy imbalance. The latter is 7.52e−5 of the escaping H₂ energy.
The [radiation budget](radiation_budget.csv) and [diagnostics](diagnostics.csv)
are separate records from the same steps.

## Predicting the held line field

The separate solver 5d4b1b2d on science-line-secant starts from
900a318f. It offers a typed `solver.h2_iteration` control on fresh
coupled clouds. Run 57 retains its original solver. For each pair,
load the preceding Run 57 checkpoint twice with empty workspaces,
cap the trial duration at the archived step and compare both clock
components. Each control recovers the entire original state exactly.
All four steps use TR-BDF2 without retries.

| Step | Method | Gas solves TR + BDF | Transfers | Newton | GMRES | Elapsed (s) |
|---:|---|---:|---:|---:|---:|---:|
| 156 | Picard | 5 + 5 | 12 | 75 | 2445 | 466.9 |
| 156 | Secant | 5 + 5 | 12 | 73 | 2380 | 104.2 |
| 170 | Picard | 15 + 16 | 33 | 92 | 3452 | 177.2 |
| 170 | Secant | 9 + 9 | 20 | 60 | 2167 | 110.7 |

The first timing includes 359.7 s of compilation. Only the step 170
pair had zero reported compilation in both solves. Here elapsed time
fell 37.5% and cumulative allocations fell from 6.93 to 4.39 GB.
These numbers measure one step and do not give peak resident memory.
The continuous run saved one sweep by reusing the previous endpoint.

The [prediction rule](../../z19-wide/three-body/iteration/README.md)
uses a least-squares combination of the latest two signed shell
energy defects. It modifies only the material field held during an
intermediate gas solve. The typed implementation reserves one final
gas solve with the fresh, unmixed field and another formal sweep.
Both [stage tests](closure.csv) must still meet 1e−6. Formal transfer
retains its 1e−12 population tolerance and the original sampling.
The predictors number four at 156 and twelve at 170. The default
Picard controls make zero predictions.

| Step | Largest ΔT magnitude (K) | Largest abundance change | Relative change in escaping H₂ energy | Imbalance, Picard → secant (erg) |
|---:|---:|---:|---:|---:|
| 156 | 9.29e−5 | 3.13e−9 | +1.54e−8 | 1.26810e41 → 1.26826e41 |
| 170 | 3.05e−4 | 5.80e−9 | +9.89e−8 | 2.18204e40 → 2.18893e40 |

The [state comparison](comparison.csv) measures absolute changes
across all shells and chemistry entries. The escape difference at 156
is much smaller than in the [time refinement](../ref156/README.md).
The signed energy discrepancy increases slightly in both trials.
Two individual steps cannot establish long-term accuracy or justify
making secant the default.

## Exact restart of the separate experiment

A second process recovered the saved step 156 secant trial from
Run 57 checkpoint 155 without the replay time cap. Starting at
the trial endpoint, let the controller choose the next step with
retained workspaces. Reload the trial file, allocate fresh workspaces
and integrate independently. The two [continuations](restart.csv)
give identical states and stage results at step 157. The two explorer
evaluations at the restart boundary agree on all 133 radial fields
and 48 scalars. The approach row compares against the trial file.
The fresh row compares against the retained continuation. Neither
row uses the original Picard solution as the expected result.

## Reproduction

Use the [Run 57 environment](../README.md), the original RUN and a fresh OUT.
Run in the verification checkout. The final check uses the node gravity
formula in the archived configuration.

```bash
set -eo pipefail
d=docs/verification/z19-density
f="$d/iteration"
mkdir "$OUT"
p="$OUT/through171"
python3 -B scripts/cloud_prefix.py "$RUN" 171 "$p" --extend
cat "$d"/{startup,continuation,crossing,origin,fallback,thermo,molecular,iteration}/prefix.sha256 | cmp - "$p/prefix.sha256"
python3 -B scripts/cloud_line_budget.py "$p" > "$p/lines.csv"
python3 -B scripts/cloud_molecular_core.py "$RUN" 1 171 > "$p/molecular.csv"
head -165 "$p/molecular.csv" | cmp - "$d/molecular/molecular.csv"
for k in solver conservation diagnostics radiation_budget h2_stages lines molecular
do
  awk -F, 'NR==1 || $1+0>164' "$p/$k.csv" | cmp - "$f/$k.csv"
done
python3 -B scripts/cloud_chemistry.py "$RUN" 165 171 | cmp - "$f/central.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 165 171 --zone binding | cmp - "$f/binding.csv"
python3 -B scripts/cloud_density.py "$RUN" --shell 55 --window 0 171 > "$OUT/gravity.csv"
cmp "$OUT/gravity.csv" "$f/gravity.csv"
PYTHONPATH=scripts python3 -B - "$RUN" "$OUT/gravity.csv" <<'PY' | cmp - "$f/rounding.csv"
import csv, math, struct, sys, tomllib
from pathlib import Path
from compare_cloud_forces import G, gravity_mismatches, halo_mass, snapshot

def bits(g):
    return struct.unpack("<I", struct.pack("<f", g))[0]

root = Path(sys.argv[1])
halo = tomllib.loads((root/"boundary.toml").read_text())["ext_halo"]
print("step,face,face_g,density_g,relative_difference,float32_steps")
for row in csv.DictReader(open(sys.argv[2])):
    if not int(row["gravity_mismatch_count"]):
        continue
    snap = snapshot(root, int(row["step"]))
    assert snap.config["hydro"].get("gravity_weight","node") == "node"
    for i in gravity_mismatches(snap, halo, saved_mass=False):
        r = snap.state["r"][i]
        def g(m):
            return -G*(m+halo_mass(halo,r))/(r*r)
        a, b = g(snap.state["m"][i]), g(math.fsum(snap.mass[:i]))
        assert bits(a) == bits(snap.frame["mom_gravity"][i-1])
        print(row["step"], i, a, b, (b-a)/a, abs(bits(a)-bits(b)), sep=",")
PY
python3 -B scripts/cloud_prefix.py "$RUN" 171 "$p"
```

For the paired trial set SOLVER to 5d4b1b2d and TABLES to the original
line data. Use Julia 1.12.6. Exclude time and allocation counters
when comparing the repeated measurement.

```bash
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER")
"${j[@]}" scripts/cloud_line_iteration.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$OUT/stages" 156 170
cmp "$OUT/stages/closure.csv" "$f/closure.csv"
cut -d, -f1-24,28 "$OUT/stages/comparison.csv" > "$OUT/states.csv"
cut -d, -f1-24,28 "$f/comparison.csv" | cmp - "$OUT/states.csv"
"${j[@]}" scripts/check_cloud_restart.jl "$TABLES" "$RUN" "$p/prefix.sha256" 156 "$OUT/restart" "$OUT/stages/trial-156.h5" --secant
cmp "$OUT/restart/restart.csv" "$f/restart.csv"
```
