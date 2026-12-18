# Signed CMB transport and coupled IR angular resolution

Keep the incident CMB and allow both signs of the departure from it.
At Run 98 step 1059 the net surface flux is outward, about 1.46e−8
erg cm⁻² s⁻¹, while the incoming hemisphere supplies 500.26 in the
same units. A uniform floor would supply unaccounted energy whenever
the gas absorbs part of the background. The [illuminated sphere](../../../README.md#can-a-uniform-floor-replace-the-incident-field)
quantifies that error for a cool absorber.

[Saved surface measurements](snapshot.csv) · [Coupled fluxes](flux.csv) ·
[Profile differences](profiles.csv) · [Solver work](work.csv) ·
[LW estimates](lw.csv) · [Numerical archive](trials.tar.xz)

## Which flux is escaping?

The incoming boundary is a fixed 54.5 K Planck field. The transient IR
sweep evolves the departure from that field with zero incident departure,
subtracting the corresponding extinction from the source. The total
energy and pressure still include the bath. This applies to group 1.
H₂ lines have their own stationary transfer and boundary condition.

At step 1059 the last shell is at 873.23 K, and its IR energy density
exceeds the bath by 9.24e−12 of the bath. In erg cm⁻² s⁻¹ the outward
gas-frame flux 0.02623172672749 nearly cancels advection −0.01967378409490
and pressure work −0.00655792803182. The group edge term vanishes at
this precision. The explorer shows luminosity averaged over the shell's
two faces in the gas frame. Inferring the small net power from those
rounded values would lose the signal.

The [snapshot calculation](../../../../../../../../../../test/ir_surface_snapshot.jl)
uses the pressure factor from the stored rays and the prescribed
incoming energy for advection. It reproduces the [step 790 assembled
flux](../../../README.md#frame-and-boundary) to within 1.0e−18 in the
same units. The estimate for step 1059 uses saved data only. This check
does not measure the physical error in the escaping luminosity.

Across all 101 shells at steps 576, 790 and 1059 the minimum gas
temperature exceeds 262 K. The smallest IR excess is in the last
shell at every sample and is positive. Neither a 54.5 K gas floor
nor a CMB energy floor would activate at these three times.

The edge is 283.46 light years from the origin. The last sample is
375251.55 s (4.34 days) after the first protostar flag at step 576.
Radiation emitted at the centre after that flag cannot physically
account for the surface signal. Earlier sources, local emission and
numerical propagation remain possible. A stationary line solve cannot
be tested by this timing argument.

## Changing the angular grid in the coupled equations

Use the [compensated replay](../../README.md) from step 1042, for
656.3782444107553 s. Only the angular representation of the initial IR
history and its quadrature vary. All trials use the same physical fields,
chemistry, gravity, energy arithmetic, timestep controller and tolerances.
The [initialization](../../../../../../../../../../test/ir_coupled_rings.jl)
splits each annulus uniformly in tangent half-height. A stationary sweep
sets the shape inside each original ring. Each direction is rescaled to
preserve the parent volume-weighted mean separately. The one-ring
endpoint reproduces the archived control exactly. These offline trials
cannot be used as continuations of Run 98.

The [replay](../../../../../../../../../../test/ir_ring_budget.jl)
recovers all 24 internal and final stage histories exactly and evaluates
the assembled boundary and interior momentum equations. Fluxes below
are in erg cm⁻² s⁻¹. Face 32 bounds shell 32 on the outside, at array
index 33. The surface column is in the fixed cloud frame.

| Rings | Accepted steps | Error rejections | GMRES iterations | Surface net | Face 32 gas frame | Sum of absolute energy imbalances / gross H₂ escape |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 0 | 36 | 1.46007621e−8 | 6.29577914e8 | 2.23e−5 |
| 2 | 5 | 4 | 278 | 1.46007725e−8 | 6.24598988e8 | 1.09e−4 |
| 4 | 6 | 4 | 318 | 1.46007280e−8 | 6.22873549e8 | 1.17e−4 |

There were no Newton rejections. Refining from one to four rings
changes the surface signal by 2.33 parts per million and the peak
interior gas-frame flux by 1.065%. Two to four rings changes the latter
by 0.276%. The largest temperature and H₂ fraction differences between
one and four rings are 0.05831 K and 1.92e−6. At two versus four rings
they are 0.0006691 K and 8.35e−8. The minimum directional intensity
remains positive at all sampled stages. No background floor was used.

The LW endpoint estimate within the shielding fit range is at most
1.17e−17 per molecule. Seventeen shells exceed the fit range.
The larger estimate of 6.42e−7 in hot material is an extrapolation.
These comparisons do not establish that LW transport can be dropped.
See the [gas balance audit](../../README.md#which-equation-fails)
for the separate cause of the repeated gas corrections.

The first refined proposals cost four error retries each. A change in
angular history alters the initial pressure even when the shell mean
energy is conserved. The adaptive steps also differ. Measure the
sensitivity to initialization with an earlier starting point and common
time grids before selecting a production resolution. The increase in
the energy imbalance requires further investigation. The solver still
defaults to one ring. Peak resident memory including Julia compilation
was 6.02–6.19 GB. The time and cumulative allocations in the work
table include compilation and were measured alongside other jobs.
They cannot be interpreted as steady-state performance.

## Restart and background controls

A 12-shell CLI test with two impact rings stored 156 half chords and
four history columns. Running two steps and resuming for one reproduced
all three uninterrupted checkpoints under h5diff. The diagnostic and
conservation CSV files, explorer frames, metadata and tracks matched
byte for byte. This small run uses analytic H₂ cooling. The angular
trials above use coupled line transfer.

The 406 illuminated-sphere checks reproduced the earlier signed
transfer table exactly at the documented Julia optimization level.
With optimization disabled, all checks still passed but some last
digits changed. Keep compiler settings fixed for exact comparisons.

## Reproduction

Use verification scripts at `5e523ac2f83fd3a8632e1e997eb90f1123d5c7bf`.
The [audit](../../../../../../../../../../test/check_coupled_rings.py)
requires Python 3.12, h5dump and h5diff. The numerical archive includes
the three original surface checkpoints, all comparison endpoints,
internal TR states and the stage tables. Internal TR states lack an
accepted continuation clock. Never resume them.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/retry/front/coupled
(cd "$d" && shasum -a 256 -c inputs.sha256)
(cd "$d/../.." && shasum -a 256 -c inputs.sha256)
w=$(mktemp -d)
tar -xJf "$d/../../checks.tar.xz" -C "$w" window
tar -xJf "$d/trials.tar.xz" -C "$w"
python3 -B test/check_coupled_rings.py "$w/window" "$w" "$w/check"
for file in "$w/check/"*; do cmp "$file" "$d/${file##*/}"; done
python3 -B - "$w/saved" "$d/snapshot.csv" <<'PY'
from pathlib import Path
import csv, hashlib, math, sys
from check_hot_background import A_RAD
from compare_cloud_states import read
folder, table = map(Path,sys.argv[1:])
rows = list(csv.DictReader(table.open()))
assert [int(r["step"]) for r in rows] == [576,790,1059]
for r in rows:
    file = folder / f"ck_{int(r['step']):09d}.h5"
    assert hashlib.sha256(file.read_bytes()).hexdigest() == r["sha256"]
    state = read(file,precise=True)[2]
    bath = A_RAD*float(r["T"])**4
    excess = [math.fsum((hi,lo,-bath))/bath for hi,lo in
              zip(state["E_1"],state["ir_lo"],strict=True)]
    assert min(state["T"]) == float(r["T_min"]) > float(r["T"])
    assert min(excess) == excess[-1] == float(r["excess"]) > 0
PY
```

To reproduce the solves, set T to the solver checkout at
`9133cb903d2b1bebb0cf9cdc99507b6c53c90cba` with Julia 1.12.6
and the [verified LIT tables](../../README.md#reproduction). Run in
the same Bash session. Wall time, compilation and memory counters vary.

```bash
export JULIA_NUM_THREADS=1 JULIA_CPU_THREADS=1 JULIA_NUM_GC_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
jl=(julia --project="$T" --startup-file=no --compiled-modules=existing -t1)
"${jl[@]}" test/check_signed_cmb.jl "$w/signed.csv"
cmp "$w/signed.csv" "$d/../../../signed.csv"
"${jl[@]}" -O0 test/ir_surface_snapshot.jl "$w"/saved/ck_*.h5 >"$w/snapshot.csv"
cmp "$w/snapshot.csv" "$d/snapshot.csv"
u=$(mktemp -d)
for p in 1 2 4; do
    "${jl[@]}" -O1 test/ir_coupled_rings.jl "$LIT" "$w/window" "$u/pilot$p" "$p" shaped 1
done
"${jl[@]}" -O1 test/ir_ring_budget.jl "$LIT" "$w/window" "$u/budget" "$u"/pilot{1,2,4}
python3 -B test/check_coupled_rings.py "$w/window" "$u" "$u/check"
for file in flux profiles lw; do cmp "$u/check/$file.csv" "$d/$file.csv"; done
```

For the small restart test, continue in the same shell.

```bash
cd "$T"
opts=(--nz 12 --every 1 --snap 1 --matched-ir --reconstruct-ir --ir-rings 2)
bin/titan run eulerian --out "$u/cli" --steps 2 "${opts[@]}"
bin/titan resume "$u/cli" --steps 1 --every 1 --snap 1
bin/titan status "$u/cli"
bin/titan run eulerian --out "$u/straight" --steps 3 "${opts[@]}"
for file in "$u"/cli/ck/ck_*.h5; do h5diff -q "$file" "$u/straight/ck/${file##*/}"; done
for file in diagnostics.csv conservation.csv export/{frames.f32,frames.json,track.csv}; do
    cmp "$u/cli/$file" "$u/straight/$file"
done
```
