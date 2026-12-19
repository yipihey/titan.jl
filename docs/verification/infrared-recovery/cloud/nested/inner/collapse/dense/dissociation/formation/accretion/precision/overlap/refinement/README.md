# Optical balance at the shock and infrared flux farther out

Run 103 step 1822 had the largest local radiation residual in its
90 advances. We repeated the same **38,290.714 s** interval on the
same 101 shells from the preceding checkpoint. Only the subdivision
changed. All 15 accepted advances used TR-BDF2 with zero retries.
Each sequence finished at the same two-word time. These replays
are separate from the continuing calculation.

| Steps | GMRES iterations | Peak local residual | Largest band there | Inflow at 11.428 R☉ (M☉/yr) | IR flux change at face 29 (erg cm⁻² s⁻¹) |
|---:|---:|---:|:---|---:|---:|
| 1 | 76 | 6.735 × 10⁻⁴ | Optical | 0.08778194 | +82,371 |
| 2 | 143 | 9.925 × 10⁻⁷ | Optical | 0.08778176 | +89,394 |
| 4 | 241 | 7.281 × 10⁻⁷ | Optical | 0.08778171 | +102,276 |
| 8 | 414 | 1.447 × 10⁻⁶ | IR | 0.08778170 | +127,151 |

## What is stable

The diagnosed surface and shock remained at the outer edges of
shells 25 and 26 at the comparison time. Inflow uses the change in
enclosed mass at the same radius divided by elapsed time. It changed
by 2.76 parts per million from one step to eight. The largest temperature
change anywhere was 0.004982 K in shell 26. The H₂ fraction, expressed
in hydrogen nuclei, changed by at most 4.62 × 10⁻⁷ in absolute terms.
The integrated escaping H₂ energy changed by 1.05 × 10⁻⁹ relative to
the eight-step result.

At shell 26 the successive differences in optical energy density,
relative to the finer value, decreased from 1.99 × 10⁻⁶ to 5.03 × 10⁻⁷
to 1.97 × 10⁻⁷. The corresponding temperature differences were
0.003685, 0.000932 and 0.000365 K. The H⁺ abundance curvature in
this shell reproduces the controller maximum on **all 15 advances**.
These are reconstructed values. Run 103 did not log the winning
component, so this check cannot exclude a tie.

## What remains unresolved

The peak local residual sums the absolute radiation equation defects
from each stage and group in one shell and divides by that shell's
final radiation energy. The peak was always in shell 26. The original
optical TR term alone contributed −4.258 × 10³⁴ erg. Its magnitude
was 99.1% of the local total. The peak fell on subdivision, then
**increased** from four to eight steps. The sum of absolute whole-system
energy imbalances grew from 1.30 × 10³³ to 1.26 × 10³⁵ erg, reaching
1.43 × 10⁻⁶ of the magnitude of net boundary work. Neither measure
is a bound on the solution error.

The largest absolute endpoint difference in IR flux lies at the
outer edge of shell 29, at 2.235 × 10¹² cm. The initial flux there
was 4.3159255 × 10⁸ erg cm⁻² s⁻¹. Successive differences **grew**
from 7,023 to 12,882 to 24,875 erg cm⁻² s⁻¹. The full versus eight-step
difference is only 8.77 × 10⁻⁵ of the peak profile magnitude, yet
it is 35.2% of the change measured there with eight steps. In the
first eighth step the TR flux rose by 93,771 and the endpoint was
only 49,863 above the initial value. The local flux trend needs an
independent check of the incoming angular state, stage reconstruction
and solver tolerance. This test provides no basis for imposing a
smaller global timestep or declaring the radiation solution converged.
The [two-sided IR replay](interface/README.md) traces the flux change
to the adjustment of stored angular intensities and tests a conservative
interface treatment on all four schedules.

[Totals](totals.csv) · [All stages](stages.csv) · [Shock samples](shock.csv)
· [Profile differences](profiles.csv)

The shock samples give temperature in K, density in g cm⁻³, number
fractions per hydrogen nucleus, group energy densities in erg cm⁻³
and fluxes at the outer face in erg cm⁻² s⁻¹. Stage optical terms
always refer to shell 26. Profile indices start at one and include
the origin for face fields. Thus flux index 30 denotes outer face 29.

## Run 104 nuclear diagnostic

The [endpoint replay](nuclear.csv) checked 17 saved states through
1878 against the solver, history export and explorer. All 119 nuclear
luminosities agreed. Shell 13 rose from 99,990.0 K to 100,037.7 K
between steps 1874 and 1875, crossing the existing 100,000 K cutoff
in residual assembly and the nuclear network. The centre was still
at 97,351.5 K. Only shell 13 contributed measurable power in the
replay at 1875. Of 5.081 × 10⁻²⁰ L☉, nearly all came from deuterium.
The first nonzero output reflects the rate cutoff. It does not
establish ignition or validate the omission of colder reactions.
The replay calls the same network and checks reporting consistency.

## Reproduction

Use the verification checkout for the audit programs, Julia with the
Run 103 project in `P`, and the same molecular tables in `LIT`.
`RUN103` is the original managed run on solver
`7c9555731060fcfd8f68859959f830eacdd18114`. Keep its Julia 1.12
environment, manifest and package image. Use a separate working
directory. The slice has the parent state at 1821 and the recorded
target at 1822. It is for analysis only.

```sh
export PYTHONPATH=test:scripts OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_GC_THREADS=1
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/refinement
w=$(mktemp -d)
python3 -B - "$RUN103" "$w/input" <<'PY'
from pathlib import Path
import sys
from cloud_slice import _copy_interval
run, out = map(Path,sys.argv[1:])
_copy_interval(run,1821,1822,out,1772,None)
PY
cmp "$w/input/pin/prefix.sha256" "$d/input.sha256"
julia --startup-file=no --compiled-modules=existing --project="$P" -O2 -t1 - \
    "$LIT" "$w/input" "$w/window" <<'JL'
include("test/native_surface_window.jl")
function save_tr(dir,before,stage,st,cfg,L,lines,res)
    Titan.save_checkpoint(joinpath(dir,"tr-only-$(st.step).h5"),stage,cfg)
end
refine_window(ARGS...,1821,1822,32,[1,2,4,8];radiation_budget=true,observe_step=save_tr)
JL
python3 -B test/test_native_surface_window.py
python3 -B test/check_optical_refinement.py "$w/input" "$w/window" "$w/out" 1822 1 2 4 8
for table in totals stages shock profiles; do cmp "$w/out/$table.csv" "$d/$table.csv"; done
```

The comparison checks both words of the simulation clock, the
controller and H₂ quadrature, the mesh and the surface selection.
The single-step control must reproduce the checkpoint in Julia and
with `h5diff`. The radiation audit integrates all six groups in
every cell before comparing every column of the solver ledger.
Profile differences retain compensated energy and density remainders.
The TR snapshots are intermediate states and cannot restart a run.

For the separate Run 104 check, use the [branch inputs](branch.sha256)
and solver project `D` at `fd831f992e68da368b9c986de41b22e928c1544f`.

```sh
mkdir "$w/branch"
python3 -B - "$RUN104" "$w/branch" <<'PY'
from pathlib import Path
import sys
from cloud_prefix import collect
run, out = map(Path,sys.argv[1:])
for name,data in collect(run,1878,start=1862).items():
    (out/name).write_bytes(data)
PY
cmp "$w/branch/prefix.sha256" "$d/branch.sha256"
julia --startup-file=no --compiled-modules=existing --project="$D" -O2 -t1 \
    scripts/cloud_nuclear.jl "$RUN104" "$d/branch.sha256" 1862 1878 > "$w/branch/nuclear.csv"
python3 -B test/check_cloud_nuclear.py "$RUN104" "$w/branch"
cmp "$d/nuclear.csv" "$w/branch/nuclear.csv"
```
